"""Check the Newton-sum enclosures against rational examples and isolated derivative roots."""
from base60 import *
from moments60 import constraints
from root57 import Q,B
from fractions import Fraction as F
from math import floor,ceil,comb
import random,sympy as sp

def checks(limit=40,denominator=128):
    X=sp.symbols('x');rng=random.Random(606164);base=[-4,-2,-1,0,1,2,4];seen=set();count=0;rows=0
    while count<limit:
        vals=[rng.randrange(-7,8) for _ in range(6)];vals.append(-sum(vals));norm=sum(e*e for e in vals)
        if not norm:continue
        proj=2*F(sum(x*y for x,y in zip(base,vals)),norm)
        xs=[x-proj*y for x,y in zip(base,vals)]
        if len(set(xs))<7 or sum(xs) or sum(a*a for a in xs)!=42:continue
        p=sp.Poly.from_list([1],X,domain=sp.QQ)
        for t in xs:p*=sp.Poly(X-sp.Rational(t.numerator,t.denominator),X)
        co=list(map(F,p.all_coeffs()));pts=[];f=p
        for d in range(7):
            pts.extend((F(a),F(b),d) for (a,b),m in f.intervals(eps=sp.Rational(1,10**18)))
            f=f.diff()
        pts.sort()
        if len(pts)!=28 or any(b>=c for (a,b,d),(c,e,f) in zip(pts,pts[1:])):continue
        word=''.join(str(d) for a,b,d in pts)
        if word in seen or word[::-1] in seen:continue
        seen.add(word);count+=1
        for side in (False,True):
            ww=word[::-1] if side else word
            zz=[(-b,-a) for a,b,d in pts[::-1]] if side else [(a,b) for a,b,d in pts]
            parms=[co[j]*(-1 if side and j%2 else 1)/(comb(7,j)*B[j-3]) for j in range(3,8)]
            vals=zz+[(v,v) for v in parms]
            for radius in (0,23):
                l=[floor(a*denominator)-radius for a,b in zz];h=[ceil(b*denominator)+radius for a,b in zz]
                for r in constraints(ww,l,h):
                    upper=r[-1]+sum(k*(b if k>0 else a) for k,(a,b) in zip(r,vals) if k)
                    assert upper>=0,(ww,r)
                    rows+=1
    return dict(rational_polynomials=count,oriented_words=2*count,interval_radii=[0,23],rows_checked=rows,contradictions=0)
def all_grids():
    from grid60 import grid
    base=checks()
    for q in (512,1024,2048):
        with grid(q):additional=checks(40,q)
        base['rows_checked']+=additional['rows_checked']
    base['grid_denominators']=[128,512,1024,2048]
    return base
if __name__=='__main__':print(json.dumps(all_grids()),flush=True)
