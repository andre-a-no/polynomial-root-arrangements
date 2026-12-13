"""Common degree-D monomials of all positive interpolation gaps."""
from base56 import *
from model56 import layout,parse,build,constraints
from trace56 import system,constraints_trace
from checkcone55 import basis,primitive
from math import gcd,lcm,prod,factorial
from functools import lru_cache
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack
from scipy.linalg import qr
import numpy as np
@lru_cache(maxsize=24000)
def rowdata(geom,tr,idx,D):
    n,reg,*_=(system if tr else build)(geom);d,bern=reg.data[abs(idx)-1]
    ex,ix=basis(n,d);ed,slot=basis(n,D)
    v=primitive([((1 if idx>0 else -1)*c*factorial(d))//prod(factorial(i) for i in e) for c,e in zip(bern,ex)])
    out=[]
    if min(v)>=0:return out
    for j,f in enumerate(basis(n,D-d)[0]):
        ids=[slot[tuple(a+b for a,b in zip(e,f))] for e,k in zip(ex,v) if k]
        vals=[k for k in v if k];out.append((j,ids,vals))
    return out
def margins(n,D):
    ex,_=basis(n,D)
    return [[0 if not e[i] else e[i]*factorial(D-1)//prod(factorial(j) for j in e) for e in ex] for i in range(n)]
class Rows:
    def __init__(self,count):self.n=count;self.rows=[];self.labels=[];self.diag=[];self.i=[];self.j=[];self.v=[]
    def add(self,key,ids,values,strict):
        if not values:return
        m=max(map(abs,values));i=len(self.rows)
        self.rows.append((ids,values));self.labels.append(key);self.diag.append((m,strict))
        self.i.extend([i]*len(ids));self.j.extend(ids);self.v.extend(val/m for val in values)
    def dense(self,indices):
        a=[]
        for i in indices:
            v=[0]*self.n
            for j,x in zip(*self.rows[i]):v[j]=int(x)
            a.append(v)
        return a
def makematrix(w,mode,D,original=None):
    tr=mode.startswith('t');b,sel=parse(mode.removeprefix('t'));g,pos=layout(w,b,sel);n,reg,*_=(system if tr else build)(g)
    ok=(constraints_trace if tr else constraints)(w,g,pos);dim=len(basis(n,D)[0]);rows=Rows(dim+(27 if original is not None else 0))
    for k in sorted(ok):
        if reg.data[abs(k)-1][0]>D:continue
        for j,ids,vals in rowdata(g,tr,k,D):rows.add(('p',k,j),ids,vals,True)
    if original is not None:
        A,E=original
        for kind,mat in (('a',A),('e',E)):
            for i,z in enumerate(mat):
                ids=np.flatnonzero(z);vs=[int(k) for k in z[ids]];is0=[dim+int(j) for j in ids]
                rows.add((kind,i,1),is0,vs,False)
                if kind=='e':rows.add((kind,i,-1),is0,[-j for j in vs],False)
        for j,row in enumerate(margins(n,D)):
            a,c=pos[j:j+2]
            ids=[i for i,x in enumerate(row) if x]+list(range(dim+a,dim+c))
            vals=[x for x in row if x]+[-1]*(c-a)
            for s in (-1,1):rows.add(('g',j,s),ids,[s*x for x in vals],False)
    return rows
def exact(rows,ids,coeffs):
    from sympy.polys.matrices import DomainMatrix
    import sympy as sp
    dense=rows.dense(ids);scales=[rows.diag[i][0] for i in ids];k=len(ids)
    def test(v):
        if any(c<0 for c in v) or not any(v):return
        t=[0]*rows.n
        for i,c in zip(ids,v):
            if c:
                jj,vals=rows.rows[i]
                for j,a in zip(jj,vals):t[j]+=int(a)*c
        if max(t)<=0 and (min(t)<0 or any(c and rows.diag[i][1] for i,c in zip(ids,v))):
            div=gcd(*v);return [[*rows.labels[i],c//div] for i,c in zip(ids,v) if c]
    for cap in (10000,100000000):
        z=[Fraction(float(x)).limit_denominator(cap)/d for x,d in zip(coeffs,scales)];den=lcm(*(q.denominator for q in z));proof=test([int(q*den) for q in z])
        if proof:return proof
    ar=np.array(dense,dtype=float)/np.array(scales)[:,None];val=np.asarray(coeffs)@ar;tol=2e-7*max(1,max(coeffs))
    cols=np.flatnonzero(abs(val)<tol)
    if k==1:return test([1])
    if not len(cols):return
    qrmat,R,perm=qr(ar[:,cols],mode='economic',pivoting=True)
    rank=min(k-1,int((np.abs(np.diag(R))>1.e-10).sum()))
    if rank==0:return
    sel=cols[perm[:rank]];M=sp.Matrix([[a[j] for a in dense] for j in sel]);null=M.to_DM().nullspace().to_Matrix()
    if not null.rows:return
    if null.rows==1:
        v=list(map(int,list(null)));return test(v) or test([-i for i in v])
    # Select a rational point in the exact nullspace close to the numerical certificate.
    N=np.array(null.tolist(),float);B=N*np.array(scales);mag=np.max(abs(B),axis=1);B/=mag[:,None]
    cc=np.linalg.lstsq(B.T,np.asarray(coeffs),rcond=1e-12)[0]
    for lim in (10**5,10**11):
        coeff=[Fraction(float(v/m)).limit_denominator(lim) for v,m in zip(cc,mag)]
        v=[sum(Fraction(int(null[i,j]))*a for i,a in enumerate(coeff)) for j in range(k)]
        den=lcm(*(a.denominator for a in v));z=test([int(a*den) for a in v])
        if z:return z
def prove(rows):
    count=len(rows.rows)
    if not count:return
    m=csr_matrix((rows.v,(rows.i,rows.j)),shape=(count,rows.n));lb=np.array([1. if s else 0. for _,s in rows.diag])
    a=hstack((-m,-np.ones((count,1))),format='csr')
    res=linprog(np.r_[np.zeros(rows.n),1.],A_ub=a,b_ub=-lb,bounds=[(1,None)]*rows.n+[(0,None)],method='highs',options={'time_limit':2})
    if not res.success or res.fun<1e-8:return
    weights=-res.ineqlin.marginals;ids=np.flatnonzero(weights>1e-11)
    if len(ids):return exact(rows,ids,weights[ids])
def check(w,mode,D,proof,original):
    rows=makematrix(w,mode,D,original);lookup=dict(zip(rows.labels,range(len(rows.rows))));total=[0]*rows.n;strict=False;seen=set()
    for *tag,c in proof:
        key=tuple(tag);assert key not in seen and key in lookup and type(c)==int and c>0;seen.add(key);i=lookup[key]
        for j,k in zip(*rows.rows[i]):total[j]+=c*k
        strict|=rows.diag[i][1]
    assert max(total)<=0 and (min(total)<0 or strict)
    return len(proof)
def batch(arg):
    mode,D,folder,seq,j=arg;d=W/folder;out=d/f'{mode}.{j}.hits';count=0
    with out.open('w')as writer:
        for w in seq:
            rows=makematrix(w,mode,D);proof=prove(rows)
            if proof:
                raw=json.dumps([D,False,proof],separators=(',',':'));print(json.dumps([w,'l'+mode,raw]),file=writer,flush=True);count+=1
    return count
def run():
    folder,modes,N,D,workers=sys.argv[1:];ws=sorted(words(),key=lambda w:hashlib.sha256((w+'mom56').encode()).digest())[:int(N)];md=modes.split(',');d=W/folder;d.mkdir(exist_ok=True)
    todo=[(m,int(D),folder,ws[j:j+55],j) for j in range(0,len(ws),55) for m in md]
    with ProcessPoolExecutor(int(workers))as pool:
        for i,n in enumerate(pool.map(batch,todo)):
            if (i+1)%12==0:print(i+1,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':md,'degree':int(D)}))
if __name__=='__main__':run()
