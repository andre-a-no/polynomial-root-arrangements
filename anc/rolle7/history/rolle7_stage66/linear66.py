"""Combine certified spectral supports with homogeneous inequalities on the word gaps."""
from base66 import *
import numpy as np
from functools import lru_cache
from block66 import tables,Q
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
def templates(w):
    from root57 import roots
    for (n,j,k,p),A in tables().items():
        orig=roots(w,n);child=roots(w,n-j)
        for flip in (0,1):
            x=(orig[::-1] if flip else orig)[:k+1];ys=(child[::-1] if flip else child)[k-p:k]
            yield (n,j,k,p,flip),A,(-1 if flip else 1),x,ys
def cut(w,tag):
    n,j,k,p,flip,i=tag
    assert flip in (0,1) and 0<=i<len(tables()[n,j,k,p])
    from root57 import roots
    a=tables()[n,j,k,p][i];sg=1-2*flip
    orig=roots(w,n);child=roots(w,n-j)
    r=np.zeros(28,dtype=np.int64)
    for t,b in zip((orig[::-1]if flip else orig),a):r[t]-=sg*b
    for y in (child[::-1]if flip else child)[k-p:k]:r[y]+=sg*Q
    assert r.sum()==0
    return -np.cumsum(r)[:27]
def system(w,cuts):
    from strong57 import matrix
    A,E=matrix(w)
    return (np.vstack([A,*[cut(w,tag)for tag in cuts]]) if cuts else A),E
def suggest(w,g,terms):
    z=np.r_[0,np.cumsum(g)];gains=[]
    for key,A,s,x,ys in terms:
        vals=s*(A@z[x]-Q*sum(z[y]for y in ys));idx=int(np.argmax(vals))
        if vals[idx]>1e-6*max(1.,z[-1]):gains.append((vals[idx],(*key,idx)))
    return [t for val,t in sorted(gains,reverse=True)[:55]]
def search(w,cap=10):
    from farkas52 import prove
    terms=list(templates(w));cuts=[]
    for _ in range(cap):
        A,E=system(w,cuts);a=A/np.max(np.abs(A),axis=1)[:,None]
        r=linprog(np.ones(27),A_ub=-csr_matrix(a),b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs',options={'time_limit':1.4})
        if r.status==2:
            pr=prove(A,E)
            if pr:return [cuts,pr]
            return
        if not r.success:return
        more=[v for v in suggest(w,r.x,terms) if v not in cuts]
        if not more:return
        cuts+=more
def replay(w,p):
    cuts,proof=p;A,E=system(w,cuts);M=np.vstack((A,E));s=[0]*27;seen=set()
    for i,c in proof:
        assert type(i)==type(c)==int and 0<=i<len(M) and i not in seen and (i>=len(A) or c>=0);seen.add(i)
        for j,v in enumerate(M[i]):s[j]+=int(v)*c
    assert max(s)<=0 and min(s)<0
    return len(proof)
