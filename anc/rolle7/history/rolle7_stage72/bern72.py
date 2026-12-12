"""Exact Bernstein subdivision for the relative velocity of two moving simple roots."""
from functools import lru_cache
from math import comb
AUDIT=None
from direction63 import halve
from velocity68 import allowed,control

def negative(coefficients,depth,strict):
    """Nonpositive on [0,1], with optional strict negativity on its interior."""
    if coefficients[0]>0 or coefficients[-1]>0:return False
    if max(coefficients)<=0:
        return not strict or min(coefficients)<0
    if depth==0:return False
    left,right=halve(coefficients)
    if strict and left[-1]>=0:return False
    return negative(left,depth-1,strict) and negative(right,depth-1,strict)

@lru_cache(maxsize=3000)
def valid(raw,strict):
    # For p(y)=sum raw[k]*y**k put y=t/(1-t); multiply by (1-t)**8.
    # The Bernstein coefficients are raw[k]/binom(8,k). The common multiplier is 280.
    bern=tuple(v*(280//comb(8,k)) for k,v in enumerate(raw))
    accept=negative(bern,3,strict)
    if accept and AUDIT is not None and max(raw)>0:
        AUDIT.add((raw,strict))
    return accept

@lru_cache(maxsize=100000)
def signs_at(word,i,slot):
    d,e=map(int,word[i:i+2])
    assert abs(d-e)>=2
    pos=neg=0
    reverse=slot<2*i+1
    pin=int(word[slot//2]) if slot%2 else -1
    for point,prefix,vanishing in [(0,word[:i],(d,e)),(1,word[:slot//2],(pin,))]:
        for j in range(8):
            if j in vanishing:continue
            exponent=7-j-prefix.count(str(j))+int(reverse)*j
            if exponent%2:neg|=1<<(8*point+j)
            else:pos|=1<<(8*point+j)
    return pos,neg

@lru_cache(maxsize=100000)
def incompatible(word,i,slot,anchor,sector,poly,g):
    d,e=map(int,word[i:i+2]);pos,neg=signs_at(word,i,slot)
    rays=allowed(pos,neg)
    if not rays:return True
    sig=1 if bool(pos&(1<<(d+1)))==bool(pos&(1<<(e+1))) else -1
    u=control(poly,anchor,e,sector);v=control(poly,anchor,d,sector)
    total=[0]*9;covered=0
    for f in rays:
        for j,z in enumerate(f):
            if z:covered|=1<<j
        c=tuple(sig*g*((d+1)*f[d+1]*x-(e+1)*f[e+1]*y) for x,y in zip(u,v))
        if not valid(c,False):return False
        for k,t in enumerate(c):total[k]+=t
    return bool((((pos|neg)&255)&~covered) or valid(tuple(total),True))

def quarters(row):
    for half in halve(row):
        yield from halve(half)

@lru_cache(maxsize=16384)
def arc(row):
    return tuple(tuple(s) for s in quarters(tuple(v*(280//comb(8,k)) for k,v in enumerate(row))))

@lru_cache(maxsize=100000)
def coverage(word,i,slot,anchor,sector,poly,g):
    d,e=map(int,word[i:i+2]);pos,neg=signs_at(word,i,slot)
    rays=allowed(pos,neg);covered=0;ok=127
    u=control(poly,anchor,e,sector);v=control(poly,anchor,d,sector)
    sig=1 if bool(pos&(1<<(d+1)))==bool(pos&(1<<(e+1))) else -1
    total=[0]*9
    for f in rays:
        for j,t in enumerate(f):
            if t:covered|=1<<j
        c=tuple(sig*g*((d+1)*f[d+1]*x-(e+1)*f[e+1]*y) for x,y in zip(u,v))
        for k,t in enumerate(c):total[k]+=t
        for k,sub in enumerate(arc(c)):
            if not negative(sub,1,False):ok&=~(1<<(2*k))
            if k<3 and sub[-1]>0:ok&=~(2<<(2*k))
    if ((pos|neg)&255)&~covered:return 127
    for k,sub in enumerate(arc(tuple(total))):
        if not negative(sub,1,True):ok&=~(1<<(2*k))
        if k<3 and sub[-1]>=0:ok&=~(2<<(2*k))
    if ok and AUDIT is not None:
        for f in rays:
            raw=tuple(sig*g*((d+1)*f[d+1]*x-(e+1)*f[e+1]*y) for x,y in zip(u,v))
            for k,sub in enumerate(arc(raw)):
                if ok&(1<<(2*k)) and max(sub)>0:
                    AUDIT.add((tuple(z*comb(8,j) for j,z in enumerate(sub)),False))
        for k,sub in enumerate(arc(tuple(total))):
            if ok&(1<<(2*k)) and max(sub)>0:
                AUDIT.add((tuple(z*comb(8,j) for j,z in enumerate(sub)),True))
    return ok

def barrier_pair(w,i,slots,sector,poly,g):
    if any(incompatible(w,i,h,j,sector,poly,g) for j,h in enumerate(slots)):return True
    mask=coverage(w,i,slots[0],0,sector,poly,g)
    return bool(mask and (mask|coverage(w,i,slots[1],1,sector,poly,g))==127)

def replay(w,p,known,full):
    from graph72 import replay as graph
    return graph(w,p,known,full)
