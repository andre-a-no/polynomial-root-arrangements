"""Exact controls for quadrature, vertex bounds, and the two exterior critical points."""
from fractions import Fraction as F
from random import Random
from itertools import product
from math import floor,ceil,comb
import sympy as sp,json
rng=Random(519283)
WEIGHTS=(41,216,27,272,27,216,41)
def primitive(roots):
    coefficients=[1]
    for r in roots:
        c=[0]*(len(coefficients)+1)
        for j,h in enumerate(coefficients):c[j]-=r*h;c[j+1]+=h
        coefficients=c
    def q(x):return sum(F(h,j+1)*x**(j+1) for j,h in enumerate(coefficients))
    def h(x):return sum(F(c,(j+1)*(j+2))*x**(j+2) for j,c in enumerate(coefficients))
    return q,h
def controls():
    for k in range(8):assert sum(F(a,840)*F(j,6)**k for j,a in enumerate(WEIGHTS))==F(1,k+1)
    n=48;tests=0;ext=0;x=sp.symbols('x')
    for _ in range(n):
        low=sorted(rng.sample(range(3,60),3));high=[v+rng.randrange(1,9) for v in low]
        theta=[F(rng.randrange(11),10) for j in low];s=[(1-z)*a+z*b for z,a,b in zip(theta,low,high)]
        a=F(rng.randrange(-80,120),3);b=a+F(rng.randrange(1,420),7)
        xint=(floor(a),ceil(a));yint=(floor(b),ceil(b));avg=0;blend=0;L=0;H=0
        for bits in product(range(2),repeat=3):
            r=[0]+[(high if e else low)[j] for j,e in enumerate(bits)]+[64];q,h=primitive(r)
            weight=F(1)
            for e,z in zip(bits,theta):weight*=z if e else 1-z
            sec=(h(b)-h(a))/(b-a);nc=0;lo=0;hi=0
            for k,t in enumerate(WEIGHTS):
                y=((6-k)*a+k*b)/6;nc+=F(t,840)*q(y)
                u=(xint[0]*(6-k)+yint[0]*k)//6;v=-(-(xint[1]*(6-k)+yint[1]*k)//6)
                pts=[u,v]+[z for z in r if u<z<v]
                lo+=F(t,840)*min(map(q,pts));hi+=F(t,840)*max(map(q,pts))
            assert nc==sec and lo<=sec<=hi
            avg+=weight*sec;L+=weight*lo;H+=weight*hi;tests+=1
        q,h=primitive([0,*s,64]);assert L<=avg==(h(b)-h(a))/(b-a)<=H
        r=sorted(rng.sample(range(-350,350),7));pol=sp.Poly(sp.prod(x-k for k in r),x)
        iso=lambda f:[(a,b) for (a,b),m in f.intervals(eps=sp.Rational(1,2**38)) if m==1]
        cr=iso(pol.diff());sc=iso(pol.diff().diff());assert len(cr)==6 and len(sc)==5
        assert 4*cr[0][0]>=5*sc[0][1]-sc[-1][0] and 4*cr[-1][1]<=5*sc[-1][0]-sc[0][1]
        ext+=2
    return dict(quadrature_moments=8,vertex_secants=tests,interior_shapes=n,exterior_extrema=ext)
if __name__=='__main__':print(json.dumps(controls()))
