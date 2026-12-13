"""Exact controls for divided differences, tangent bounds and root-order constraints."""
from base50 import *
from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random
from support50 import full_rows
import sympy as sp,numpy as np
rng=Random(501173)
def primitive(s):
    poly=[1]
    for r in s:
        out=[0]*(len(poly)+1)
        for k,a in enumerate(poly):out[k]-=r*a;out[k+1]+=a
        poly=out
    def H(z):return sum(F(a,(j+1)*(j+2))*z**(j+2) for j,a in enumerate(poly))
    def Q(z):return sum(F(a,j+1)*z**(j+1) for j,a in enumerate(poly))
    def sec(a,b):return Q(a) if a==b else (H(a)-H(b))/(a-b)
    return H,Q,sec
def moment(roots,knots):
    out=0
    for marks in product(range(3),repeat=5):
        val=1
        for r,i in zip(roots,marks):val*=knots[i]-r
        for i in range(3):val*=factorial(marks.count(i))
        out+=val
    return F(out,factorial(7))
def main():
    for step in range(180):
        s=sorted(rng.sample(range(21),5));H,Q,sec=primitive(s)
        a,b,c,d=[rng.randrange(21) for i in range(4)]
        assert sec(a,b)-sec(c,d)==(a-c)*moment(s,(a,b,c))+(b-d)*moment(s,(b,c,d))
        assert H(a)-H(b)-(a-b)*Q(b)==(a-b)**2*moment(s,(a,b,b))
    # Exact tangent-envelope check in every bounded branch of a quintic integrand.
    n=0
    for case in range(52):
        roots=sorted(rng.sample(range(35),5));H,Q,sec=primitive(roots)
        for j in range(4):
            a,b=roots[j:j+2];r=F(a*2+b,3);alpha=Q(r);sg=1 if (4-j)%2 else -1
            # H''=S, positive S yields a minimum, negative S a maximum.
            for x,y in [(a,b),(b,a)]:
                virtual=H(y)+(x-y)*Q(y)-alpha*x
                assert sg*(virtual-(H(r)-alpha*r))>=0
                n+=1
    x=sp.symbols('x');num=0;rows=0
    for _ in range(65):
        roots=sorted(rng.sample(range(150),7));poly=sp.Poly(sp.prod(x-r for r in roots),x);z=[]
        for d in range(7):
            for (a,b),m in poly.intervals(eps=sp.Rational(1,2**38)):assert m==1;z.append((a,b,d))
            poly=poly.diff()
        z.sort()
        if any(b>=c for (a,b,d),(c,e,f) in zip(z,z[1:])):continue
        w=''.join(str(d) for a,b,d in z);A,E=full_rows(w)
        lo=np.array([int(sp.floor(c*2**40))-int(sp.ceiling(b*2**40)) for (a,b,d),(c,e,f) in zip(z,z[1:])],dtype=object)
        hi=np.array([int(sp.ceiling(e*2**40))-int(sp.floor(a*2**40)) for (a,b,d),(c,e,f) in zip(z,z[1:])],dtype=object)
        def maxv(M):return M.clip(0)@hi+M.clip(max=0)@lo
        assert min(maxv(A))>=0 and min(maxv(E))>=0 and min(maxv(-E))>=0
        s=[(a,b) for a,b,d in z if d==2]
        assert 2*(roots[-1]-roots[0])<=3*(s[-1][1]-s[0][0])
        num+=1;rows+=len(A)+len(E)
    print(json.dumps(dict(divided_difference_trials=180,tangent_controls=n,strict_polynomials=num,order_rows=rows)))
if __name__=='__main__':main()
