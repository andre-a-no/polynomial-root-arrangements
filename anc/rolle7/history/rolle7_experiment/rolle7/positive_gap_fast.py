"""Cached sparse proposals for the unchanged primitive exact verifier."""
from functools import lru_cache
from fractions import Fraction as F
from math import gcd,lcm
import numpy as np
from scipy.sparse import csc_matrix,vstack,diags
from . import primitive as p

@lru_cache(None)
def template(sign,degree,products):
    import json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    tail=json.loads((root/'data/certificates_n6.json').read_text())
    tail=next(iter(tail));polys=p.constraints(tail,sign);polys=[{m:int(v) for m,v in q.items()} for q in polys]
    entries=[([], {(0,)*5:1})]+[([i],q) for i,q in enumerate(polys)]
    if products:
        for i,a in enumerate(polys):
            for j in range(i,len(polys)):
                b=polys[j]
                if not a or not b or sum(next(iter(a)))+sum(next(iter(b)))>degree:continue
                q={}
                for m,c in a.items():
                    for n,d in b.items():
                        t=tuple(x+y for x,y in zip(m,n));q[t]=q.get(t,0)+c*d
                q={m:c for m,c in q.items() if c};g=gcd(*q.values());q={m:c//g for m,c in q.items()};entries.append(([i,j],q))
    basis=p.monomials(degree);lookup={m:i for i,m in enumerate(basis)};indptr=[0];indices=[];values=[];labels=[];norms=[]
    for ids,q in entries:
        if not q:continue
        d=sum(next(iter(q)))
        if d>degree:continue
        norm=max(abs(v) for v in q.values())
        for mon in p.monomials(degree-d):
            for m,c in q.items():indices.append(lookup[tuple(a+b for a,b in zip(m,mon))]);values.append(c)
            indptr.append(len(values));labels.append((ids,mon));norms.append(norm)
    A=csc_matrix((np.array(values,dtype=np.int64),np.array(indices),np.array(indptr)),shape=(len(basis),len(labels)))
    scaled=vstack((A.astype(float)@diags(1/np.array(norms)),csc_matrix(np.ones((1,len(labels))))),format='csc')
    return polys,A,scaled,labels

def solve(tail,sign,degree=8,products=True,seconds=10):
    from scipy.optimize import linprog
    from flint import fmpq_mat
    polys,A,base,labels=template(sign,degree,products);new=p.constraints(tail,sign);signs=[]
    for a,b in zip(polys,new):
        m=next(iter(a));s=int(b[m]/a[m])
        if s not in(-1,1) or any(b.get(n)!=s*c for n,c in a.items()) or len(a)!=len(b):raise ValueError('Cached template mismatch')
        signs.append(s)
    columnsign=np.array([np.prod([signs[i] for i in ids],dtype=np.int64) for ids,mon in labels]);scaled=base@diags(columnsign);scaled=scaled.tocsc()
    # The normalization row always has positive coefficients.
    scaled[-1,:]=1.
    rhs=np.r_[np.zeros(A.shape[0]),1.]
    r=linprog(np.zeros(A.shape[1]),A_eq=scaled,b_eq=rhs,bounds=(0,None),method='highs',options={'threads':1,'time_limit':seconds,'maxiter':50000})
    if not r.success:return None,r.status
    for tol in(1e-8,1e-12,0):
        support=np.flatnonzero(r.x>tol).tolist()
        exact=np.vstack((A[:,support].toarray()*columnsign[support],np.ones(len(support),dtype=np.int64)))
        rr,rank=fmpq_mat(np.column_stack((exact,rhs.astype(int))).tolist()).rref()
        if rank!=len(support):continue
        vals=[];good=True
        for j,i in enumerate(support):
            if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=rr[j,len(support)];v=F(int(q.p),int(q.q))
            if v<0:good=False;break
            vals.append((i,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints))
        cert={'degree':degree,'terms':[[labels[i][0],list(labels[i][1]),v//g] for i,v in ints if v]}
        try:p.verify(tail,sign,cert)
        except ValueError:continue
        return cert,0
    return None,99

@lru_cache(None)
def primal_engine(sign,degree,products):
    import highspy
    from scipy.sparse import csr_matrix
    polys,A,base,labels=template(sign,degree,products);B=csr_matrix(base[:-1].T);lp=highspy.HighsLp()
    lp.num_col_=B.shape[1];lp.num_row_=B.shape[0];lp.col_cost_=np.zeros(B.shape[1]);lp.col_lower_=np.full(B.shape[1],-np.inf);lp.col_upper_=np.full(B.shape[1],np.inf)
    lp.row_lower_=np.ones(B.shape[0]);lp.row_upper_=np.full(B.shape[0],np.inf)
    lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=B.indptr;lp.a_matrix_.index_=B.indices;lp.a_matrix_.value_=B.data
    h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.passModel(lp)
    return h,np.arange(B.shape[0],dtype=np.int32)

def solve_primal(tail,sign,degree=8,products=False,seconds=5):
    import highspy
    from flint import fmpq_mat
    polys,A,base,labels=template(sign,degree,products);new=p.constraints(tail,sign)
    signs=[int(b[next(iter(a))]/a[next(iter(a))]) for a,b in zip(polys,new)]
    if any(any(b.get(m)!=s*c for m,c in a.items()) or len(a)!=len(b) for s,a,b in zip(signs,polys,new)):raise ValueError('Template sign mismatch')
    columnsign=np.array([int(np.prod([signs[i] for i in ids])) for ids,mon in labels]);h,indices=primal_engine(sign,degree,products)
    h.changeRowsBounds(len(labels),indices,np.where(columnsign>0,1.,-np.inf),np.where(columnsign>0,np.inf,-1.))
    h.setOptionValue('time_limit',h.getRunTime()+seconds);h.run();status=h.getModelStatus()
    if status==highspy.HighsModelStatus.kOptimal:return None,2
    if status!=highspy.HighsModelStatus.kInfeasible:return None,4
    _,has,ray=h.getDualRay()
    if not has:return None,4
    weights=ray*columnsign
    if sum(weights)<0:weights=-weights
    for tol in (1e-8,1e-12,0):
        support=np.flatnonzero(abs(weights)>tol).tolist()
        exact=np.vstack((A[:,support].toarray()*columnsign[support],np.ones(len(support),dtype=np.int64)));rhs=np.r_[np.zeros(A.shape[0],dtype=np.int64),1]
        rr,rank=fmpq_mat(np.column_stack((exact,rhs)).tolist()).rref()
        if rank!=len(support):continue
        vals=[];good=True
        for j,i in enumerate(support):
            if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=rr[j,len(support)];v=F(int(q.p),int(q.q))
            if v<0:good=False;break
            vals.append((i,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints))
        cert={'degree':degree,'terms':[[labels[i][0],list(labels[i][1]),v//g] for i,v in ints if v]}
        try:p.verify(tail,sign,cert)
        except ValueError:continue
        return cert,0
    return None,99
