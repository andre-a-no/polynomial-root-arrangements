"""Exact signs for two-anchor relative velocities on a dyadic cover of the crossing sector."""
from functools import lru_cache,reduce
from math import gcd,comb
import sympy as sp
from bern72 import signs_at,barrier_pair,negative
from velocity68 import allowed,control
from direction63 import halve

def primitive(v):
    scale=reduce(gcd,v,0)
    return tuple(x//scale for x in v) if scale>1 else tuple(v)

@lru_cache(maxsize=40000)
def nonpositive(row,strict):
    if negative(row,2,strict):return True
    if row[0]>0 or row[-1]>0:return False
    if sum(comb(8,k)*v for k,v in enumerate(row))>=int(not strict):return False
    raw=[v*comb(8,k) for k,v in enumerate(row)]
    while raw and not raw[0]:raw.pop(0)
    while raw and not raw[-1]:raw.pop()
    if not raw:return not strict
    if raw[0]>0:return False
    poly=sp.Poly.from_list(list(reversed(raw)),sp.Symbol('x'),domain=sp.ZZ)
    if strict:return poly.count_roots(0,sp.oo)==0
    return all(not (m%2 and f.count_roots(0,sp.oo)) for f,m in poly.sqf_list()[1])

@lru_cache(maxsize=30000)
def inequalities(w,i,h,j,s,poly,g):
    d,e=map(int,w[i:i+2]);pos,neg=signs_at(w,i,h)
    sig=1 if bool(pos&(1<<(d+1)))==bool(pos&(1<<(e+1))) else -1
    u=control(poly,j,e,s);v=control(poly,j,d,s)
    unique=set();covered=0
    for f in allowed(pos,neg):
        for k,t in enumerate(f):
            if t:covered|=1<<k
        c=tuple(sig*g*((d+1)*f[d+1]*x-(e+1)*f[e+1]*y)*(280//comb(8,k)) for k,(x,y) in enumerate(zip(u,v)))
        if any(c):unique.add(primitive(c))
    if ((pos|neg)&255)&~covered:return None
    return tuple(sorted(unique))

def on_open(rows):
    if not rows:return False
    if any(not nonpositive(r,False) for r in rows):return False
    total=primitive(tuple(map(sum,zip(*rows))))
    return nonpositive(total,True)

def at_center(rows):
    values=[sum(v*comb(8,i) for i,v in enumerate(r)) for r in rows]
    return bool(values and max(values)<=0 and min(values)<0)

def cover(first,second,depth):
    if not (at_center(first) or at_center(second)):return False
    if on_open(first) or on_open(second):return True
    if not depth:return False
    def cut(rows):
        pairs=[halve(r) for r in rows]
        return tuple(primitive(a) for a,b in pairs),tuple(primitive(b) for a,b in pairs)
    l,r=cut(first);a,b=cut(second)
    return cover(l,a,depth-1) and cover(r,b,depth-1)

@lru_cache(maxsize=30000)
def exact_barrier(w,i,slots,s,poly,g):
    if barrier_pair(w,i,slots,s,poly,g):return True
    a,b=(inequalities(w,i,h,j,s,poly,g) for j,h in enumerate(slots))
    return a is None or b is None or cover(a,b,7)
