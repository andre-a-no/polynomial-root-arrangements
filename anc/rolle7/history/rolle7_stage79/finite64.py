"""Exact endpoint and Bernstein sign tests after removing shared pinned factors."""
from math import comb,factorial
from functools import lru_cache
from direction63 import one_sign,sign
@lru_cache(maxsize=10000)
def signs(poly):
    assert 2<=len(poly)<=8 and poly[-1]>0
    k=len(poly)-1
    sectors=[[] for _ in range(3)];on=[[],[]]
    for d in range(7):
        a=[comb(j,d)*poly[j] for j in range(d,k+1)]
        if not a:
            for c in sectors+on:c.append((0,0))
            continue
        n=len(a)-1;b=[sum(comb(j,t)*a[j] for j in range(t,n+1)) for t in range(n+1)]
        middle=[sum(a[j]*comb(n-j,h-j) for j in range(h+1)) for h in range(n+1)]
        for idx,r in enumerate(([v*(-1)**j for j,v in enumerate(a)],middle,b)):
            beta=[v*(factorial(n)//comb(n,j)) for j,v in enumerate(r)]
            s=one_sign(beta);sectors[idx].append((s,s)if s else(-1,1))
        on[0].append((sign(a[0]),)*2);on[1].append((sign(b[0]),)*2)
    return sectors,on

@lru_cache(maxsize=10000)
def mask(poly,g):
    import sympy as sp
    k=len(poly)-1;assert 1<=k<=7 and poly[-1]>0 and g in (-1,1)
    if k==7 and g<0:return 0
    if k<=4 or k==5 and g==1:return 15
    x=sp.symbols('x');p=sp.Poly.from_list(list(reversed(poly)),x)
    sq=p.sqf_list()[1]
    if sum(m*s.count_roots(-sp.oo,sp.oo) for s,m in sq)<k:return 15
    mult=[next((m for v,m in sq if v.eval(t)==0),0) for t in (0,1)]
    return sum(1<<index for index in range(4) if any(mult[t]-((index>>t)&1)>=3 for t in (0,1)))
