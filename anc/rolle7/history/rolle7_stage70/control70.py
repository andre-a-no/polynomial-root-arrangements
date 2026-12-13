"""Known realizable wall crossings for rational septics at the normalized anchors."""
from fractions import Fraction as F
from math import comb,floor,ceil
from random import Random
import sympy as sp
import marked57
import root57
import contact70
from support50 import full_rows

def examples():
    reference=[-4,-2,-1,0,1,2,4]
    rng=Random(7081)
    x=sp.symbols('x')
    for fixed in (-1,0,1):
        for attempt in range(100):
            free=[u for u in reference if u!=fixed]
            vector=[rng.randrange(-7,8) for _ in range(5)]
            vector.append(-sum(vector))
            norm=sum(v*v for v in vector)
            if not norm:continue
            factor=F(2*sum(u*v for u,v in zip(free,vector)),norm)
            rs=[F(fixed)]+[u-factor*v for u,v in zip(free,vector)]
            if len(set(rs))!=7 or sum(rs) or sum(u*u for u in rs)!=42:continue
            p=sp.Poly(sp.prod(x-u for u in rs),x,domain='QQ')
            coeff=[F(z) for z in p.all_coeffs()]
            z=[coeff[k]/(comb(7,k)*root57.B[k-3]) for k in range(3,8)]
            points=[]
            for d in range(7):
                points.extend((F(a),F(b),d) for (a,b),m in p.intervals(eps=sp.Rational(1,10**18)))
                p=p.diff()
            points.sort()
            ties=[i for i in range(27) if points[i][1]>=points[i+1][0]]
            if len(ties)!=1:continue
            i=ties[0]
            if not all(a==b==fixed for a,b,d in points[i:i+2]):continue
            if {pt[2] for pt in points[i:i+2]}!={0,5 if fixed else 6}:continue
            for order in (points,points[:i]+[points[i+1],points[i]]+points[i+2:]):
                yield ''.join(str(d) for a,b,d in order),i,[(a,b) for a,b,d in order],z
            break
        else:raise AssertionError(f'No generic control at {fixed}')

def nearby(w,i,pts,z):
    x=sp.symbols('x')
    p=x**7-21*x**5+sum(comb(7,j)*root57.B[j-3]*z[j-3]*x**(7-j) for j in range(3,8))
    fixed=[(a,b,int(d)) for (a,b),d in zip(pts,w) if d!="0"]
    for shift in (F(1,2**60),F(-1,2**60)):
        moved=sp.Poly(p+shift,x,domain="QQ")
        rr=[(F(a),F(b),0) for (a,b),m in moved.intervals(eps=sp.Rational(1,10**33))]
        allpts=sorted(fixed+rr)
        if ''.join(str(d) for a,b,d in allpts)!=w:continue
        if not all(b<c for (a,b,d),(c,e,f) in zip(allpts,allpts[1:])):continue
        if allpts[i+1][1]-allpts[i][0]>F(1,1024):continue
        z1=z.copy();z1[-1]+=shift/root57.B[-1]
        return [(a,b) for a,b,_ in allpts],z1
    raise AssertionError("Could not isolate the neighboring strict realization")

def run():
    old=marked57.matrix;marked57.matrix=full_rows;marked57.begin.cache_clear()
    q=1024;words=0;count=0;maxscale=10**22
    try:
        for w,i,pts,z in examples():
            for method in ("closure","slab"):
                pp,zz=(pts,z) if method=="closure" else nearby(w,i,pts,z)
                coords=pp+[(v,v) for v in zz]
                lo=[floor(a*maxscale) for a,b in coords]
                hi=[ceil(b*maxscale) for a,b in coords]
                context=contact70.enhanced(q,i,i+1,True) if method=="closure" else contact70.slab(q,i,i+1)
                with context:
                    for use in (False,True):
                        if use:
                            lower=[floor(a*q) for a,b in pp]
                            upper=[ceil(b*q) for a,b in pp]
                        else:lower,upper=marked57.initial(w)
                        m=marked57.model57(w,lower,upper,use)
                        for row in m.rows:
                            val=row[-1]*maxscale+sum(c*(b if c>=0 else a) for c,a,b in zip(row,lo,hi))
                            assert val>=0,(method,w,i,row)
                        count+=len(m.rows)
            words+=1
    finally:
        marked57.matrix=old;marked57.begin.cache_clear()
    assert words==6
    return words,count
