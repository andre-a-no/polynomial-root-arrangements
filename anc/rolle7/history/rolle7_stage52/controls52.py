"""Exact rational controls for both coupled-gap inequalities."""
from fractions import Fraction as F
from random import Random
from math import factorial,floor,ceil
import json
rng=Random(52073)
def expectation(left,right):
    c=[F(1)]
    for a,b in [*((x,1-x) for x in left),*((F(1),x-1) for x in right)]:
        n=[F(0)]*(len(c)+1)
        for k,v in enumerate(c):n[k]+=v*a;n[k+1]+=v*b
        c=n
    z=sum(a/(k+1) for k,a in enumerate(c))
    return sum(a/(k+2) for k,a in enumerate(c))/z,z
def run():
    harmonic=0;moments=0;quantized=0
    for _ in range(500):
        n=rng.randrange(3,8);k=rng.randrange(1,n)
        sides=[sorted(F(x) for x in rng.sample(range(1,110),length)) for length in (k,n-k)]
        sum0,sum1=[sum(1/x for x in side) for side in sides];sides[1]=[v*sum1/sum0 for v in sides[1]]
        total=sides[0][-1]+sides[1][-1];assert sum(1/x for x in sides[0])==sum(1/x for x in sides[1])
        bounds=[]
        for side in sides:
            l=u=1;e=h=0
            for v in side[1:]:
                er=F(rng.randrange(5),149);eh=F(rng.randrange(5),151)
                l+=F(floor(128*(side[0]+er*total)/v),128);u+=F(ceil(128*(side[0]-eh*total)/v),128)
                e+=er;h+=eh
            bounds.append((l,u,e,h))
        for i,j in [(0,1),(1,0)]:
            l,_,e,_=bounds[i];_,u,_,h=bounds[j]
            err=len(sides[j])*e+len(sides[i])*h
            assert l*sides[j][0]<=u*sides[i][0]+err*total;harmonic+=1
        L=rng.randrange(0,6);R=rng.randrange(0,6-L)
        a=[F(rng.randrange(65),64) for j in range(L)];b=[F(rng.randrange(65),64) for j in range(R)]
        true,z=expectation(a,b);C=factorial(1+L+R)//(factorial(L)*factorial(R));assert z>=F(1,C)
        au=[max(F(0),v-F(rng.randrange(12),64)) for v in a];bu=[min(F(1),v+F(rng.randrange(12),64)) for v in b]
        al=[min(F(1),v+F(rng.randrange(12),64)) for v in a];bl=[max(F(0),v-F(rng.randrange(12),64)) for v in b]
        lo,_=expectation(al,bl);hi,_=expectation(au,bu);assert lo<=true<=hi;moments+=1
        aa=[min(1,max(0,v+F(rng.randrange(-4,5),64))) for v in a];bb=[min(1,max(0,v+F(rng.randrange(-4,5),64))) for v in b]
        vv,_=expectation(aa,bb);assert abs(vv-true)<=C*sum(abs(x-y) for x,y in zip(aa+bb,a+b));quantized+=1
    return dict(harmonic_inequalities=harmonic,moment_monotonicity=moments,moment_error_bounds=quantized)
if __name__=='__main__':print(json.dumps(run()))
