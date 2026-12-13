"""Equilibrated numerical proposals, accepted only by the existing exact verifier."""
from functools import lru_cache
from fractions import Fraction as F
from math import gcd,lcm
import json,time
import numpy as np
from scipy.sparse import diags,csc_matrix,vstack
from . import primitive as p,positive_gap_fast as fast
from .anchor_model import ROOT

@lru_cache(None)
def sextic_roots():return json.loads((ROOT/'data/certificates_n6.json').read_text())

@lru_cache(None)
def rational_roots(tail):
    row=sextic_roots()[tail]
    if 'roots' in row:return tuple(F(r) for r in row['roots'])
    from .witnesses import scaled_value
    coefficients=row['coefficients'];roots=[]
    for i,c in enumerate(tail):
        if c!='0':continue
        a,b=row['boundaries'][i:i+2];den=row['denominator'];left=scaled_value(coefficients,a,den)
        for _ in range(40):
            middle=a+b;den*=2;value=scaled_value(coefficients,middle,den)
            if value==0:a=b=middle;break
            if (value>0)==(left>0):a,b=middle,2*b;left=value
            else:a,b=2*a,middle
        roots.append(F(a+b,2*den))
    if len(roots)!=6 or any(a>=b for a,b in zip(roots,roots[1:])):raise ValueError('Witness root approximation lost order')
    return tuple(roots)

def numerical_roots(tail):
    roots=rational_roots(tail);span=roots[-1]-roots[0]
    return np.array([float((r-roots[0])/span) for r in roots])

def witness_gaps(tail):
    r=rational_roots(tail);return np.array([float(b-a) for a,b in zip(r,r[1:])])

def recover(tail,sign,degree,A,labels,columnsign,weights):
    from flint import fmpq_mat
    for tol in (1e-8,1e-12,0):
        support=np.flatnonzero(abs(weights)>tol).tolist()
        if not support:continue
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
        return cert
    return None

def matrix(tail,sign,degree,products,rho):
    polys,A,base,labels=fast.template(sign,degree,products);actual=p.constraints(tail,sign);signs=[]
    for a,b in zip(polys,actual):
        m=next(iter(a));s=int(b[m]/a[m])
        if s not in(-1,1) or len(a)!=len(b) or any(b.get(k)!=s*c for k,c in a.items()):raise ValueError('Template mismatch')
        signs.append(s)
    columnsign=np.array([int(np.prod([signs[i] for i in ids])) for ids,mon in labels])
    gaps=witness_gaps(tail);logs=np.log(gaps);logs-=logs.mean()
    exponent=np.array(p.monomials(degree))@logs*rho;row_scale=np.exp(np.clip(exponent,-100,100))
    scaled=(diags(row_scale)@A).tocsc();norm=np.maximum(np.asarray(abs(scaled).max(axis=0).toarray()).ravel(),1e-100)
    scaled=(scaled@diags(columnsign/norm)).tocsc()
    return A,labels,columnsign,scaled

def solve(tail,sign,degree,products=False,seconds=20,method='highs-ipm',rho=1):
    started=time.monotonic();A,labels,columnsign,B=matrix(tail,sign,degree,products,rho);built=time.monotonic()
    if method in ('highs-ipm','highs-ds'):
        from scipy.optimize import linprog
        C=vstack((B,csc_matrix(np.ones((1,B.shape[1])))),format='csc');rhs=np.r_[np.zeros(B.shape[0]),1.]
        r=linprog(np.zeros(B.shape[1]),A_eq=C,b_eq=rhs,bounds=(0,None),method=method,options={'threads':1,'time_limit':seconds,'maxiter':200000})
        status=r.status;weights=r.x if r.success else None;message=r.message
    else:
        import highspy
        C=B.T.tocsr();lp=highspy.HighsLp();lp.num_col_=C.shape[1];lp.num_row_=C.shape[0];lp.col_cost_=np.zeros(C.shape[1]);lp.col_lower_=np.full(C.shape[1],-np.inf);lp.col_upper_=np.full(C.shape[1],np.inf)
        lp.row_lower_=np.ones(C.shape[0]);lp.row_upper_=np.full(C.shape[0],np.inf)
        lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=C.indptr;lp.a_matrix_.index_=C.indices;lp.a_matrix_.value_=C.data
        h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('time_limit',seconds);h.setOptionValue('solver','ipm' if method=='primal-ipm' else 'simplex');h.setOptionValue('presolve','on');h.passModel(lp);h.run();state=h.getModelStatus();message=h.modelStatusToString(state)
        status=2 if state==highspy.HighsModelStatus.kOptimal else 4;weights=None
        if state==highspy.HighsModelStatus.kInfeasible:
            _,has,weights=h.getDualRay()
            if has:
                status=0
                if sum(weights)<0:weights=-weights
            else:weights=None
    cert=recover(tail,sign,degree,A,labels,columnsign,weights) if weights is not None else None
    if status==0 and cert is None:status=99
    return cert,status,{'method':method,'rho':rho,'rows':A.shape[0],'columns':A.shape[1],'nonzeros':A.nnz,'build_seconds':round(built-started,3),'seconds':round(time.monotonic()-started,3),'solver_message':message}
