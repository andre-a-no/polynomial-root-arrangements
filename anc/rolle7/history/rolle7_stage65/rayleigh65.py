"""Linear bounds for each derivative root from the Rayleigh quotient on a truncated root list."""
from base65 import *
from math import gcd
from functools import lru_cache,reduce
from contextlib import contextmanager
from itertools import combinations_with_replacement
import marked57 as marked, root57 as root,rank62
@lru_cache(None)
def weights(n,k):
    tail=n-k;out=set()
    for v in combinations_with_replacement((0,1,2,4,8),k):
        if not v[-1]:continue
        sq=[(tail*x)**2 for x in v]+[tail*sum(v)**2];g=reduce(gcd,sq)
        out.add(tuple(x//g for x in sq))
    return sorted(out)
@lru_cache(120)
def rows(w):
    rows=[]
    for n in range(3,8):
        x=root.roots(w,n);y=root.roots(w,n-1)
        for flip in (False,True):
            ix=x[::-1] if flip else x;iy=y[::-1] if flip else y;sg=-1 if flip else 1
            for k in range(1,n):
                for v in weights(n,k):
                    r=[0]*34;r[iy[k-1]]=sg*sum(v)
                    for i,a in zip(ix,v):r[i]-=sg*a
                    rows.append(tuple(r))
    return rows
@contextmanager
def enhanced(q):
    with rank62.enhanced(q):
        old=marked.model57
        def model(w,l,h,use):return root.Data(w,old(w,l,h,use).rows+rows(w))
        marked.model57=model
        try:yield
        finally:marked.model57=old
def search(w,q,depth,rounds,sub):
    with enhanced(q):
        t=marked.run(w,depth,rounds,sub)
        if t:return [q,t]
def replay(w,p):
    q,t=p
    with enhanced(q):return marked.replay(w,t)
