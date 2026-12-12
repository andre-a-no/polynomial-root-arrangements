"""Exact quadratic remainders on all three cubic-derivative roots together."""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,polynomial_cone
NV=5

def signature(word):
    tail,mean=p.signature(word)
    return (tail,mean,*[(-1)**word[i+1:].count('0') for i,c in enumerate(word) if c=='4'])
def reflected(k):return (k[0][::-1],-k[1],-k[4],-k[3],-k[2])

def remainder(coeff,divisor):
    c=[dict(q) for q in coeff];lc=divisor[-1]
    if set(lc)!={(0,)*len(next(iter(lc)))}:raise ValueError('Nonconstant leading term')
    leading=next(iter(lc.values()))
    for k in range(len(c)-1,len(divisor)-2,-1):
        term=p.scale(c[k],1/leading)
        for j,q in enumerate(divisor):c[k-len(divisor)+1+j]=p.add(c[k-len(divisor)+1+j],p.scale(p.mul(term,q),-1))
    if any(c[len(divisor)-1:]):raise ValueError('Division did not cancel high coefficients')
    return c[:len(divisor)-1]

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
    ant=[{}]+[p.scale(q,F(1,i+1)) for i,q in enumerate(Q)]
    remainders=[remainder(f,D[3]) for f in (ant,*D[:3])]
    return [p.primitive(r[2]) for r in remainders]

def constraints(key):
    tail,mean,*z=key;B=p.constraints(tail,mean);positions=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(6)];markers=positions[3]
    for derivative,c in enumerate(model()):
        signs=z if derivative==0 else [(-1)**sum(x>m for x in positions[derivative-1]) for m in markers]
        if signs[0]==signs[2]!=signs[1]:B.append(p.scale(c,signs[0]))
    return [],B

def verify(key,cert):polynomial_cone.verify(*constraints(key),NV,cert)
def solve(key,degree=5,seconds=5):return polynomial_cone.solve(*constraints(key),NV,degree,seconds)
