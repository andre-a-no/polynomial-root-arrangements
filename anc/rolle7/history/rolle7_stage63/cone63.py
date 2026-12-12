"""Homogeneous root gaps, exact ratio bounds and exact certificates of forced zero gaps."""
from base63 import *
from math import gcd,lcm
from functools import lru_cache
import numpy as np,subprocess
from scipy.optimize import linprog
from scipy.optimize._highspy import _core as core
from scipy.sparse import csr_matrix
from itertools import combinations
from strong57 import matrix
from windows62 import triples
import native63
from fractions import Fraction
S=1024
@lru_cache(maxsize=1)
def binary():
    folder=tempfile.TemporaryDirectory();exe=Path(folder.name)/'chart'
    subprocess.run(['g++','-std=c++17','-O3',ROOT/'chart63.cpp','-o',exe],check=True)
    return folder,exe
def chartrows(w):
    A,E=matrix(w);rows=set()
    for r in np.vstack((E,-E,A)):
        v=list(map(int,r));ts=tuple((i,k) for i,k in enumerate([-v[0],*(a-b for a,b in zip(v,v[1:])),v[-1]]) if k)
        if ts and len(ts)<=9 and max(abs(k) for _,k in ts)<=2**24:rows.add(ts)
    return sorted(rows,key=lambda t:(len(t),max(abs(v) for i,v in t),t))[:280]
def render(w,cuts):
    rows=chartrows(w)
    return w+'\n'+str(len(rows))+'\n'+''.join(str(len(r))+' '+ ' '.join(f'{i} {k}' for i,k in r)+'\n' for r in rows)+str(len(cuts))+'\n'+''.join(' '.join(map(str,c))+'\n' for c in cuts)
def native(w,raw,mode,tree=None):
    with tempfile.TemporaryDirectory() as d:
        i=Path(d)/'data';o=Path(d)/'tree';i.write_text(raw)
        if tree is not None:o.write_text(tree)
        p=subprocess.run([binary()[1],i,str(mode),o],capture_output=True,check=False,text=True)
        if mode=='bounds' and p.returncode==3:return None
        p.check_returncode()
        if mode=='bounds':
            a=np.fromstring(p.stdout,dtype=np.int32,sep=' ').reshape(-1,2);assert a.shape==(3276,2);return a
        if mode=='check':
            count=int(p.stdout);assert count==len(tree.splitlines());return count
        return o.read_text() if o.exists() else None
def mrows(w,rs):
    A,E=matrix(w)
    if rs is None:return np.vstack((A,E,-E))
    mids=np.arange(27);i,j,k=triples
    left=(i[:,None]<=mids)&(mids<j[:,None]);both=(i[:,None]<=mids)&(mids<k[:,None])
    l,h=rs.T
    c=np.vstack((A,E,-E,(S*left-l[:,None]*both)[l>0],(h[:,None]*both-S*left)[h<S]))
    return np.unique(c//np.maximum(1,np.gcd.reduce(abs(c),axis=1))[:,None],axis=0)
def solver(M):
    scales=np.maximum(1,abs(M).max(1));mat=csr_matrix(M/scales[:,None]);nr=len(M)
    z=core.HighsLp();z.num_col_=27;z.num_row_=nr+1;z.col_lower_=[0.]*27;z.col_upper_=[1.]*27;z.col_cost_=[0.]*27
    mat=csr_matrix(np.vstack((M/scales[:,None],np.ones(27))))
    z.row_lower_=[0.]*nr+[1.];z.row_upper_=[1e30]*nr+[1.]
    a=z.a_matrix_;a.format_=core.MatrixFormat.kRowwise;a.start_=mat.indptr;a.index_=mat.indices;a.value_=mat.data
    hp=core._Highs();hp.setOptionValue('output_flag',False);hp.setOptionValue('threads',1);hp.setOptionValue('solver','simplex');hp.passModel(z)
    return hp,scales
D=2**40
def weights(hp,scales):
    ds=np.array(hp.getSolution().row_dual[:-1]);indices=np.flatnonzero(ds>1.e-12)
    return [[int(i),int(round(float(ds[i])*D/int(scales[i])))] for i in indices if round(float(ds[i])*D/int(scales[i]))>0]
def lower(M,a,b,s,terms):
    v=[s*D*int(a<=i<b) for i in range(27)]
    for j,k in terms:
        assert type(j)==type(k)==int and 0<=j<len(M) and k>0
        for i,m in enumerate(M[j]):
            if m:v[i]-=k*int(m)
    return min(v)
def support(w,mode):
    M=mrows(w,None);hp,scales=solver(M);result=[];ix=np.arange(27,dtype=np.int32)
    pairs={(0,i) for i in range(1,28)}|{(i,i+1) for i in range(27)}
    for d in '012345':
        pos=[i for i,c in enumerate(w) if c==d]
        pairs.update(zip(pos,pos[1:]));pairs.add((pos[0],pos[-1]))
    for a,b in sorted(pairs):
        target=np.array([float(a<=i<b) for i in range(27)])
        for s in (-1,1):
            hp.changeColsCost(27,ix,s*target);hp.run()
            if hp.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            if (s==1 and hp.getObjectiveValue()<1/65536) or (s==-1 and hp.getObjectiveValue()<=-1+1/65536):continue
            t=weights(hp,scales);val=lower(M,a,b,s,t)*65536//D
            if val> (0 if s==1 else -65536):result.append([a,b,s,val,t])
    return result
def ratio_cuts(w,p):
    d=np.full((28,28),65536,np.int64);d[np.tril_indices(28)]=0
    M=mrows(w,None)
    for a,b,s,v,t in p:
        assert type(a)==type(b)==type(v)==int and 0<=a<b<28 and s in (-1,1) and v<=lower(M,a,b,s,t)*65536//D
        u,j=(b,a) if s==1 else (a,b);d[u,j]=min(d[u,j],-v)
    for i in range(28):d=np.minimum(d,d[:,i,None]+d[i,None,:])
    a,b,c=triples
    if np.any(d[a,c]<=0) or np.any(d[a,b]<=0) or np.any(d[b,c]<=0):return None
    l1=-d[b,a];h1=d[a,b];l2=-d[c,b];h2=d[b,c];lo=S*l1//(l1+h2);hi=(S*h1+h1+l2-1)//(h1+l2)
    return list(zip(map(int,a),map(int,b),map(int,c),map(int,lo),map(int,hi)))
def exactzero(M):
    # A nonnegative combination of rows equal to a nonpositive, nonzero vector
    # contradicts strict positivity of all adjacent gaps.
    from sympy.polys.matrices import DomainMatrix
    import sympy as sp
    A=np.vstack((M,np.eye(27,dtype=np.int64)));sc=np.maximum(1,abs(A).max(1))
    X=np.vstack(((A/sc[:,None]).T,np.r_[np.zeros(len(M)),np.ones(27)]))
    out=linprog(np.zeros(len(A)),A_eq=csr_matrix(X),b_eq=[0]*27+[1],bounds=(0,None),method='highs')
    if not out.success:return None
    ids=np.flatnonzero(out.x>1e-10)
    Z=sp.Matrix(A[ids].T.tolist());basis=Z.nullspace()
    if len(basis)!=1:return None
    u=basis[0];den=lcm(*(int(v.q) for v in u));v=[int(x*den) for x in u]
    if max(v)<=0:v=[-x for x in v]
    if min(v)<0 or not any(c>0 and i>=len(M) for i,c in zip(ids,v)):return None
    return [[int(i),k] for i,k in zip(ids,v) if k and i<len(M)]
def checkzero(M,ts):
    row=[0]*27
    for j,k in ts:
        assert type(j)==type(k)==int and 0<=j<len(M) and k>0
        for i,x in enumerate(M[j]):row[i]+=k*int(x)
    assert max(row)<=0 and min(row)<0
    return 1
def test(w,mode='base',nodes=1):
    p=support(w,mode) if mode=='lp' else []
    cuts=ratio_cuts(w,p) if p else []
    if cuts is None:return [p,'linear']
    raw=render(w,cuts);rs=native(w,raw,'bounds')
    if rs is None:return [p,'chart','-1 0\n']
    M=mrows(w,rs);c=exactzero(M)
    if c and checkzero(M,c):return [p,'zero',c]
    if nodes>1:
        tree=native(w,raw,nodes)
        if tree:return [p,'chart',tree]
def replay(w,pr):
    p,mode,*data=pr;cuts=ratio_cuts(w,p) if p else []
    if mode=='linear':assert cuts is None;return 1
    assert cuts is not None;raw=render(w,cuts)
    if mode=='chart':return native(w,raw,'check',data[0])
    assert mode=='zero';rs=native(w,raw,'bounds');assert rs is not None
    return checkzero(mrows(w,rs),data[0])
