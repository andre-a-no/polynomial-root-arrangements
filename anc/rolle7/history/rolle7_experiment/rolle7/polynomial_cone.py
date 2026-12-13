"""Sparse numerical proposals for exact homogeneous polynomial identities."""
from fractions import Fraction as F
from math import gcd,lcm
from functools import lru_cache
import numpy as np
from scipy.sparse import csc_matrix,vstack
from .primitive import monomials,mul,add

def verify(E,B,nv,certificate):
    total={};seen=set();positive=False
    for kind,index,mon,weight in certificate['terms']:
        if kind not in('E','B') or type(index)is not int or type(weight)is not int or weight==0 or(kind=='B' and weight<0):raise ValueError('Bad polynomial term')
        if len(mon)!=nv or any(type(x)is not int or x<0 for x in mon):raise ValueError('Bad monomial')
        polys=E if kind=='E' else [{(0,)*nv:F(1)}]+B
        if not 0<=index<len(polys):raise ValueError('Bad polynomial index')
        tag=(kind,index,tuple(mon))
        if tag in seen:raise ValueError('Repeated term')
        seen.add(tag);term=mul(polys[index],{tuple(mon):weight})
        if any(sum(m)!=certificate['degree'] for m in term):raise ValueError('Wrong degree')
        total=add(total,term);positive|=kind=='B'
    if total or not positive:raise ValueError('Polynomial identity fails')

@lru_cache(maxsize=4000)
def polynomial_block(poly,nv,degree):
    basis=monomials(degree,nv);lookup={m:i for i,m in enumerate(basis)};d=sum(poly[0][0]);multipliers=monomials(degree-d,nv);indices=[];values=[];indptr=[0]
    for mon in multipliers:
        for m,c in poly:indices.append(lookup[tuple(a+b for a,b in zip(m,mon))]);values.append(c)
        indptr.append(len(values))
    matrix=csc_matrix((np.array(values,dtype=np.int64),np.array(indices),np.array(indptr)),shape=(len(basis),len(multipliers)))
    return matrix,multipliers

def build(E,B,nv,degree):
    from scipy.sparse import hstack
    blocks=[];labels=[];bounds=[]
    for kind,polys in (('E',E),('B',[{(0,)*nv:F(1)}]+B)):
        for index,poly in enumerate(polys):
            if not poly or sum(next(iter(poly)))>degree:continue
            if any(F(c).denominator!=1 for c in poly.values()):raise ValueError('Uncleared coefficient')
            terms=sorted((m,int(c)) for m,c in poly.items());sign=1 if terms[0][1]>0 else -1;terms=tuple((m,c*sign) for m,c in terms)
            matrix,multipliers=polynomial_block(terms,nv,degree);blocks.append(matrix if sign>0 else -matrix)
            labels.extend((kind,index,mon) for mon in multipliers);bounds.extend([(None,None) if kind=='E' else (0,None)]*len(multipliers))
    return hstack(blocks,format='csc'),labels,bounds

def solve(E,B,nv,degree,seconds=5,method='highs',scales=None):
    from scipy.optimize import linprog
    from flint import fmpq_mat
    basis=monomials(degree,nv);A,labels,bounds=build(E,B,nv,degree)
    from scipy.sparse import diags
    C=A.astype(float)
    if scales is not None:
        logs=np.log(scales);logs-=logs.mean();C=diags(np.exp(np.clip(np.array(basis)@logs,-100,100)))@C
    norms=np.maximum(abs(C).max(axis=0).toarray().ravel(),1e-100)
    normal=np.array([int(k=='B') for k,i,m in labels]);C=vstack((C@diags(1/norms),csc_matrix(normal[None,:])),format='csc');rhs=np.r_[np.zeros(len(basis)),1.]
    r=linprog(np.zeros(len(labels)),A_eq=C,b_eq=rhs,bounds=bounds,method=method,options={'threads':1,'time_limit':seconds,'maxiter':100000})
    if not r.success:return None,r.status
    for tol in (1e-8,1e-12,0):
        support=np.flatnonzero(abs(r.x)>tol).tolist();M=np.vstack((A[:,support].toarray(),normal[support]));rr,rank=fmpq_mat(np.column_stack((M,rhs.astype(int))).tolist()).rref()
        if rank!=len(support):continue
        vals=[];good=True
        for j,i in enumerate(support):
            if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=rr[j,len(support)];v=F(int(q.p),int(q.q))
            if labels[i][0]=='B' and v<0:good=False;break
            vals.append((i,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints))
        cert={'degree':degree,'terms':[[labels[i][0],labels[i][1],list(labels[i][2]),v//g] for i,v in ints if v]}
        try:verify(E,B,nv,cert)
        except ValueError:continue
        return cert,0
    return None,99

def solve_primal(E,B,nv,degree,seconds=10,scales=None):
    import highspy
    from flint import fmpq_mat
    from scipy.sparse import diags
    A,labels,bounds=build(E,B,nv,degree);C=A.astype(float)
    if scales is not None:
        logs=np.log(scales);logs-=logs.mean();C=diags(np.exp(np.clip(np.array(monomials(degree,nv))@logs,-100,100)))@C
    norms=np.maximum(abs(C).max(axis=0).toarray().ravel(),1e-100);C=(C@diags(1/norms)).T.tocsr();eq=np.array([k=='E' for k,i,m in labels]);normal=(~eq).astype(np.int64)
    lp=highspy.HighsLp();lp.num_col_=C.shape[1];lp.num_row_=C.shape[0];lp.col_cost_=np.zeros(C.shape[1]);lp.col_lower_=np.full(C.shape[1],-np.inf);lp.col_upper_=np.full(C.shape[1],np.inf)
    lp.row_lower_=np.where(eq,0.,1.);lp.row_upper_=np.where(eq,0.,np.inf);lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=C.indptr;lp.a_matrix_.index_=C.indices;lp.a_matrix_.value_=C.data
    h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('time_limit',seconds);h.setOptionValue('presolve','on');h.setOptionValue('solver','simplex');h.passModel(lp);h.run();state=h.getModelStatus()
    if state==highspy.HighsModelStatus.kOptimal:return None,2
    if state!=highspy.HighsModelStatus.kInfeasible:return None,4
    _,has,ray=h.getDualRay()
    if not has:return None,4
    if sum(ray[~eq])<0:ray=-ray
    for tol in(1e-8,1e-12,0):
        support=np.flatnonzero(abs(ray)>tol).tolist();M=np.vstack((A[:,support].toarray(),normal[support]));rhs=np.r_[np.zeros(A.shape[0],dtype=np.int64),1]
        keep=np.any(M!=0,axis=1)|(rhs!=0);rr,rank=fmpq_mat(np.column_stack((M[keep],rhs[keep])).tolist()).rref()
        if rank!=len(support):continue
        values=[];good=True
        for j,i in enumerate(support):
            if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=rr[j,len(support)];v=F(int(q.p),int(q.q))
            if not eq[i] and v<0:good=False;break
            values.append((i,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in values));ints=[(i,int(v*den)) for i,v in values];g=gcd(*(v for i,v in ints))
        cert={'degree':degree,'terms':[[labels[i][0],labels[i][1],list(labels[i][2]),v//g] for i,v in ints if v]}
        try:verify(E,B,nv,cert)
        except ValueError:continue
        return cert,0
    return None,99
