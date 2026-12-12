"""Exact sign test for the relative velocity of two unpinned simple roots."""
from functools import lru_cache
from math import comb
from shapes58 import polynomials

@lru_cache(maxsize=1)
def rays():
    out=[]
    for coefficients in [(1,),*polynomials()]:
        at_zero=tuple(coefficients)+(0,)*(8-len(coefficients))
        at_one=tuple(sum(comb(j,k)*at_zero[j] for j in range(k,8)) for k in range(8))
        for sign in (-1,1):
            values=tuple(sign*v for v in at_zero+at_one)
            plus=sum(1<<j for j,v in enumerate(values) if v>0)
            minus=sum(1<<j for j,v in enumerate(values) if v<0)
            out.append((plus,minus,values[:8]))
    assert len(out)==4110
    return out

@lru_cache(maxsize=32768)
def allowed(pos,neg):
    return tuple(jets for plus,minus,jets in rays() if not (plus&~pos or minus&~neg))

@lru_cache(maxsize=8192)
def control(poly,a,j,sector):
    # Coefficients of (a-x)^(j+1) H^(j)(x)/j!.
    coefficients=[0]*9
    for degree in range(j,len(poly)):
        for t in range(j+2):
            coefficients[degree-j+t]+=poly[degree]*comb(degree,j)*comb(j+1,t)*a**(j+1-t)*(-1)**t
    if sector==0:return tuple((-1)**i*v for i,v in enumerate(coefficients))
    if sector==2:return tuple(sum(comb(i,h)*coefficients[i] for i in range(h,9)) for h in range(9))
    # (1+y)^8 times the polynomial evaluated at x=y/(1+y).
    return tuple(sum(comb(8-i,h-i)*coefficients[i] for i in range(h+1)) for h in range(9))

@lru_cache(maxsize=100000)
def incompatible(word,i,slot,anchor,sector,poly,g):
    d,e=map(int,word[i:i+2]);assert abs(d-e)>=2
    pos=neg=0
    reverse=slot<2*i+1
    pin=int(word[slot//2]) if slot%2 else -1
    for point,prefix,vanishing in [(0,word[:i],(d,e)),(1,word[:slot//2],(pin,))]:
        for j in range(8):
            if j in vanishing:continue
            exponent=7-j-prefix.count(str(j))+int(reverse)*j
            if exponent%2:neg|=1<<(8*point+j)
            else:pos|=1<<(8*point+j)
    conformal=allowed(pos,neg)
    if not conformal:return True
    sig=1 if bool(pos&(1<<(d+1)))==bool(pos&(1<<(e+1))) else -1
    u=control(poly,anchor,e,sector);v=control(poly,anchor,d,sector)
    strict=0
    covered=0
    for f in conformal:
        for j,z in enumerate(f):
            if z:covered|=1<<j
        c=[sig*g*((d+1)*f[d+1]*x-(e+1)*f[e+1]*y) for x,y in zip(u,v)]
        if max(c)>0:return False
        strict+=min(c)<0
    return bool(strict or ((pos|neg)&255)&~covered)
