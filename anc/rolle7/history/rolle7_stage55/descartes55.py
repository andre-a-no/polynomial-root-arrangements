"""Possible signs of Bernstein coefficients, with exact root counts on an interval."""
from functools import lru_cache
from itertools import product
from math import comb
@lru_cache(None)
def strings(n,left,right,count):
    out=[]
    for inside in product((-1,0,1),repeat=n-1):
        p=(left,*inside,right);s=[v for v in p if v]
        if sum(a!=b for a,b in zip(s,s[1:]))==count:out.append(p)
    return out
@lru_cache(None)
def possible(jets):
    prev={(1,)};out=[]
    for n,(a,b,roots) in enumerate(reversed(jets),start=1):
        group=[]
        for s in strings(n,a,b,roots):
            known=[(i,(y>x)-(y<x)) for i,(x,y) in enumerate(zip(s,s[1:])) if x!=y or x==0]
            if any(all(r[i]==k for i,k in known) for r in prev):group.append(s)
        if not group:return None
        out.append(tuple(next(iter(c)) if len(c)==1 else 2 for c in map(set,zip(*group))))
        prev=group
    return tuple(reversed(out))
def interval(w,a,b):
    if b<a:return tuple(s[::-1] for s in interval(w,b,a))
    jets=[]
    for d in range(7):
        c=str(d)
        sig=lambda j:0 if w[j]==c else (-1)**w[j+1:].count(c)
        jets.append((sig(a),sig(b),w[a+1:b].count(c)))
    fs=possible(tuple(jets));assert fs is not None
    return fs
