"""Global supporting planes to a nontrivial extreme root of a truncated derivative."""
from pathlib import Path
from functools import lru_cache
from math import comb
from fractions import Fraction
import json
SCALE=8192
ROOT=Path(__file__).resolve().parent
def polynomial(xs):
    a=[1]
    for x in xs:a=[v-x*u for v,u in zip([0]+a,a+[0])]
    return a
def exact(n,j,k,anchors):
    # The contact root is zero. The truncation point is the positive integer c.
    assert 1<=j<n and 1<=k<=n-j and len(anchors)==k
    c=anchors[-1];assert c>0
    rest=list(anchors[:-1])+[c]*(n-k)
    R=polynomial(rest)
    if not R[j]:return None
    r=Fraction(R[j-1],R[j])
    xs=[r]+rest
    if max(xs[:k])>=c:return None
    p=polynomial(xs)
    dp=[comb(i,j)*p[i] for i in range(j,n+1)]
    for _ in range(n-k-j):
        b=[None]*(len(dp)-1);b[-1]=dp[-1]
        for i in range(len(b)-1,0,-1):b[i-1]=dp[i]+c*b[i]
        assert dp[0]+c*b[0]==0
        dp=b
    if dp[0]!=0 or dp[1]<=0 or min(dp[1:])<0:return None
    den=(j+1)*p[j+1]
    weights=[Fraction(polynomial(xs[:i]+xs[i+1:])[j],den) for i in range(n)]
    assert sum(weights)==1 and min(weights)>=0
    # Symmetry permits any permutation on the k unrestricted coordinates.
    weights=sorted(weights[:k])+[sum(weights[k:])]
    suffix=[int(SCALE*sum(weights[i:])) for i in range(k+1)]+[0]
    return tuple(a-b for a,b in zip(suffix,suffix[1:]))
@lru_cache(None)
def tables():
    import numpy as np
    raw=json.loads((ROOT/'supports.json').read_text());out={}
    for key,records in raw.items():
        n,j,k=map(int,key.split(','));u=[]
        for a in records:
            v=exact(n,j,k,tuple(a));assert v is not None
            u.append(v)
        arr=np.array(sorted(set(u)),dtype=np.int64);assert len(arr)
        out[n,j,k]=arr
    return out
def localrows(w,l,h):
    import numpy as np
    from root57 import roots
    allrows=[]
    for (n,j,k),A in tables().items():
        orig=roots(w,n);child=roots(w,n-j)
        for flip in (False,True):
            x=(orig[::-1] if flip else orig)[:k+1];ix=np.asarray(x);sign=-1 if flip else 1
            y=(child[::-1] if flip else child)[k-1]
            L=np.asarray(l,dtype=np.int64)[ix];H=np.asarray(h,dtype=np.int64)[ix]
            v=np.column_stack((L,H,L+H,3*L+H,L+3*H))
            # Include supports near the two extremal displacements of the last free root.
            scores=(sign*A)@v
            ids=sorted(set(np.argmax(scores,axis=0).tolist()))
            for i in ids:
                r=[0]*34;r[y]=sign*SCALE
                for t,b in zip(x,A[i]):r[t]-=sign*int(b)
                allrows.append(tuple(r))
    return allrows
from contextlib import contextmanager
@contextmanager
def enhanced(q):
    import marked57 as md,root57 as rt,rank62
    with rank62.enhanced(q):
        old=md.model57
        def model(w,l,h,use):return rt.Data(w,old(w,l,h,use).rows+localrows(w,l,h))
        md.model57=model
        try:yield
        finally:md.model57=old
def search(w,q=1024,depth=4,rounds=6,sub=3):
    import marked57 as md
    with enhanced(q):
        t=md.run(w,depth,rounds,sub)
        if t:return [q,t]
def replay(w,p):
    import marked57 as md
    with enhanced(p[0]):return md.replay(w,p[1])
