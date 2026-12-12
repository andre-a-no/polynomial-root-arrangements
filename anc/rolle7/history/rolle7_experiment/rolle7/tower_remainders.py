"""Simultaneous derivative-root sign constraints from divided differences.

At k ordered roots of a divisor, alternating signs of f force the sign
of the leading coefficient of f modulo that divisor. No floating roots
are used by the polynomial verifier.
"""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,cubic_remainders as cr,polynomial_cone
NV=5

def alternating(signs):
    return signs[-1] if all(s==signs[-1]*(-1)**(len(signs)-1-i) for i,s in enumerate(signs)) else 0

def signature(word):
    tail,ms=p.signature(word);flags=[]
    for j in range(1,5):flags.append(alternating([(-1)**word[i+1:].count('0') for i,c in enumerate(word) if c==str(j+1)]))
    return (tail,ms,*flags)
def reflected(k):return(k[0][::-1],-k[1],*[(1 if j%2==0 else -1)*k[j+1] for j in range(1,5)])

def implies(candidate,required):return candidate[:2]==required[:2] and all(not b or a==b for a,b in zip(candidate[2:],required[2:]))

@lru_cache(None)
def model():
    X=[{tuple(int(i==j) for j in range(NV)):F(1)} for i in range(NV)];R=[{}]
    for x in X:R.append(p.add(R[-1],x))
    Q=[p.const(1)]
    for r in R:
        out=[{} for _ in range(len(Q)+1)]
        for i,c in enumerate(Q):out[i]=p.add(out[i],p.scale(p.mul(c,r),-1));out[i+1]=p.add(out[i+1],c)
        Q=out
    D=[Q]
    for _ in range(5):D.append(p.derivative(D[-1]))
    ant=[{}]+[p.scale(q,F(1,i+1)) for i,q in enumerate(Q)];forms=[]
    for j in range(1,5):
        for a,f in enumerate((ant,*D[:j])):forms.append((j,a,p.primitive(cr.remainder(f,D[j])[-1])))
    return forms

def constraints(key):
    tail,ms,*flags=key;B=p.constraints(tail,ms);pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(6)]
    for j,a,poly in model():
        s=flags[j-1] if a==0 else alternating([(-1)**sum(r>m for r in pos[a-1]) for m in pos[j]])
        if s:B.append(p.scale(poly,s))
    return [],B

def verify(key,cert):polynomial_cone.verify(*constraints(key),NV,cert)
def solve(key,degree=6,seconds=5):return polynomial_cone.solve(*constraints(key),NV,degree,seconds)
