"""Exact affine enclosures of shifted elementary symmetric functions on root boxes."""
from contextlib import contextmanager
from itertools import product
from functools import lru_cache
from math import comb
import polar61 as polar
import root57 as root

def elementary(xs):
    a=[1]
    for x in xs:
        a.append(0)
        for k in range(len(a)-1,0,-1):a[k]+=x*a[k-1]
    return a

@lru_cache(maxsize=1800)
def facets(l,h,t):
    n=len(l);mid=[(a+b)//2 for a,b in zip(l,h)];center=[t-v for v in mid]
    # The slopes only select a supporting direction; all bounds below use every vertex.
    slopes=[elementary(center[:i]+center[i+1:]) for i in range(n)]
    grad=[[0]*n]+[[-s[m-1] for s in slopes] for m in range(1,n+1)]
    low=[None]*(n+1);high=[None]*(n+1)
    for vertex in product(*[(a,) if a==b else (a,b) for a,b in zip(l,h)]):
        es=elementary([t-u for u in vertex])
        for m in range(2,n+1):
            v=es[m]-sum(c*u for c,u in zip(grad[m],vertex))
            if low[m] is None or v<low[m]:low[m]=v
            if high[m] is None or v>high[m]:high[m]=v
    return [(grad[m],low[m],high[m]) for m in range(2,n+1)]

def constraints(w,l,h,q):
    rows=[]
    for n in range(3,8):
        ix=root.roots(w,n);a=tuple(l[i] for i in ix);b=tuple(h[i] for i in ix)
        for t in sorted({-q,0,q,(a[n//2]+b[n//2])//2}):
            for m,(sl,lo,hi) in enumerate(facets(a,b,t),2):
                v=[comb(n,m)*u for u in root.val(m,t)]
                for i,slope in zip(ix,sl):v[i]-=q*slope
                neg=[-u for u in v];v[-1]-=lo;neg[-1]+=hi
                rows.extend((root.norm(v),root.norm(neg)))
    return rows

@contextmanager
def enhanced():
    original=polar.model
    def model(w,l,h,q,use):
        return root.Data(w,original(w,l,h,q,use).rows+constraints(w,l,h,q))
    polar.model=model
    try:yield
    finally:polar.model=original

def search(w,q=1024,depth=5,rounds=6,sub=4):
    with enhanced():return polar.search(w,q,depth,rounds,sub)
def replay(w,p):
    with enhanced():return polar.replay(w,p)
