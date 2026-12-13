"""Withheld realizations and independent exact real-root counts for sign tests."""
import json
import random
from functools import reduce
from math import gcd
import sympy as sp

def audit_signs(records):
    unique=set()
    for raw,strict in records:
        f=tuple(raw)
        while f and not f[0]:f=f[1:]
        while f and not f[-1]:f=f[:-1]
        assert f and f[0]<0
        div=reduce(gcd,f)
        unique.add((tuple(x//div for x in f),strict))
    x=sp.symbols('x')
    for f,strict in sorted(unique):
        poly=sp.Poly.from_list(list(reversed(f)),x,domain=sp.ZZ)
        if strict:assert poly.count_roots(0,sp.oo)==0
        else:
            for factor,multiplicity in poly.sqf_list()[1]:
                if multiplicity%2:assert factor.count_roots(0,sp.oo)==0
    return len(unique)

def check_subdivision():
    from fractions import Fraction as F
    from math import comb
    from bern72 import arc
    checks=0
    for degree in range(9):
        basis=tuple(int(j==degree) for j in range(9))
        for k,sub in enumerate(arc(basis)):
            for u in (F(0),F(1,3),F(1,2),F(2,3),F(1)):
                x=(k+u)/4
                actual=sum(z*comb(8,j)*u**j*(1-u)**(8-j) for j,z in enumerate(sub))
                expected=280*(1<<16)*x**degree*(1-x)**(8-degree)
                assert actual==expected
                checks+=1
    return checks

def check_sturm_cases():
    from exact72 import nonpositive
    from math import comb
    # Raw monomial coefficients, sign on the positive half-line.
    examples=[([-4,0,4,0,-1],True,False),([-40001,0,40000,0,-10000],True,True),
              ([-39999,0,40000,0,-10000],False,False),([0,-1,2,-1],True,False),
              ([0,0,-1],True,True),([0],True,False),([-1,1,-1],True,True),
              ([-1,3,-1],False,False)]
    for coefficients,weak,strict in examples:
        raw=coefficients+[0]*(9-len(coefficients))
        bern=tuple(v*(280//comb(8,k)) for k,v in enumerate(raw))
        assert nonpositive(bern,False)==weak and nonpositive(bern,True)==strict
    return 2*len(examples)

def check_graphs(waves,known,base,check):
    from graphcontrol64 import adapt
    records={}
    for wave in waves:
        for w,(p,count) in wave.items():
            if p[0]=='reverse':w=w[::-1];p=p[1]
            records.setdefault(json.dumps(p),(w,p))
    if not records:return dict(patterns=0,oriented_examples=0,attempts=0)
    can={min(w,w[::-1]) for w in known};near=set()
    for w in base:
        for j in range(27):
            other=w[:j]+w[j+1]+w[j]+w[j+2:]
            if other in known:near.add(min(other,other[::-1]))
    rng=random.Random(720717)
    held=set(rng.sample(sorted(near),min(64,len(near))))
    held.update(rng.sample(sorted(can-held),128-len(held)))
    held|={w[::-1] for w in held};training=known-held
    full=base|{w[::-1] for w in base}|held
    cnt=0;tested=set()
    for source,p in records.values():
        for w in sorted(held):
            name=p[0]
            if name in ('drop71','finite2','pinned') or name.endswith(('_drop72','_pin72')):
                a=adapt(w,source,'pinned',p[-1])
                if a is None:continue
                q=[*p[:-1],a]
            else:q=p
            assert check(w,q,training,full)==0,(w,q)
            tested.add(w);cnt+=1
    assert tested==held
    return dict(patterns=len(records),oriented_examples=len(tested),attempts=cnt)

def crossing_controls(waves):
    """Use rational septics with a transversal meeting of their order-zero and order-two roots."""
    from fractions import Fraction as F
    from math import prod
    from exact72 import exact_barrier
    x=sp.Symbol('x')
    directions=set()
    for wave in waves:
        for p,n in wave.values():
            if p[0]=='reverse':p=p[1]
            if len(p)==4:directions.add((tuple(p[1]),p[2]))
    directions=sorted(directions)
    picks=directions if len(directions)<=8 else [directions[i*(len(directions)-1)//7] for i in range(8)]
    rng=random.Random(722881);fixtures=checks=0;sectors=set()
    while fixtures<6:
        others=[F(a) for a in rng.sample([i for i in range(-10,11) if i],5)]
        u=sum(1/a for a in others)
        if not u or -1/u in others:continue
        roots=[F(0),*others,-1/u]
        p=sp.Poly(prod(x-z for z in roots),x,domain=sp.QQ)
        first=F(p.diff().eval(0));third=F(p.diff((x,3)).eval(0))
        assert not p.eval(0) and not p.diff((x,2)).eval(0)
        if not first or not third:continue
        marks=[]
        for d in range(7):
            marks.extend((F(a),F(b),d) for (a,b),m in p.intervals(eps=sp.Rational(1,10**18)))
            p=p.diff()
        marks.sort()
        ties=[i for i in range(len(marks)-1) if marks[i][1]>=marks[i+1][0]]
        if len(ties)!=1:continue
        i=ties[0]
        if sorted(m[2] for m in marks[i:i+2])!=[0,2] or any(m[:2]!=(0,0) for m in marks[i:i+2]):continue
        if not 3<=i<=23:continue
        fixtures+=1
        for a,b in [(i+2,i+4),(i-1,i+3),(i-2,i)]:
            A=(marks[a-1][1]+marks[a][0])/2;B=(marks[b-1][1]+marks[b][0])/2
            assert A<B and A*B!=0
            scale=B-A;z=-A/scale
            sector=int(z>0)+int(z>1)
            for coeff,g in picks:
                v0=-g*sum(c*z**k for k,c in enumerate(coeff))*scale**6/first
                v2=-g*sum(k*(k-1)*coeff[k]*z**(k-2) for k in range(2,len(coeff)))*scale**4/third
                if v0==v2:continue
                digits=[str(m[2]) for m in marks]
                digits[i:i+2]=['0','2'] if v0>v2 else ['2','0']
                w=''.join(digits)
                assert not exact_barrier(w,i,(2*a,2*b),sector,coeff,g),(coeff,g,w)
                checks+=1;sectors.add(sector)
    assert sectors=={0,1,2} and checks>=3*fixtures
    return dict(polynomials=fixtures,transversal_crossings=checks,sectors=len(sectors))
