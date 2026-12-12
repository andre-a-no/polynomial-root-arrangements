"""Exact three-point derivative sign certificates. All arithmetic here is integer."""
from functools import lru_cache
from math import comb
from cone73 import rays

def signature(w,i):
    return tuple(0 if d==int(w[i]) else (-1)**sum(v==str(d) for v in w[i+1:]) for d in range(8))

def pattern(w,indices):
    i,j,k=indices
    assert 0<=i<j<k<28
    return signature(w,i),signature(w,j),signature(w,k)

@lru_cache(maxsize=16384)
def conformal(left,right):
    target=left+right
    pos=sum(1<<j for j,s in enumerate(target) if s>0)
    neg=sum(1<<j for j,s in enumerate(target) if s<0)
    return tuple(tuple(poly) for p,n,poly in rays() if p & ~pos == n & ~neg == 0)

def features():
    yield from ((a,a,0) for a in range(8))
    for a in range(8):
        for b in range(a+1,8):
            for e in (-1,1):yield a,b,e

def mid_sign(mid,f):
    a,b,e=f;x,y=mid[a],e*mid[b]
    return None if x*y<0 else (x+y>0)-(x+y<0)

@lru_cache(maxsize=250000)
def bernstein_row(d,m,h,n):
    # 105*n^7 times a degree-seven Bernstein coefficient on [m/n,(m+1)/n].
    return tuple(0 if k<d else comb(k,d)*n**(7-(k-d))*sum(
        comb(k-d,v)*m**(k-d-v)*comb(h,v)*(105//comb(7,v))
        for v in range(min(h,k-d)+1)) for k in range(8))

@lru_cache(maxsize=60000)
def controls(poly,d,m,n):
    return tuple(sum(a*b for a,b in zip(poly,bernstein_row(d,m,h,n))) for h in range(8))

@lru_cache(maxsize=150000)
def barrier(left,mid,right,m,n,f):
    a,b,e=f;sg=mid_sign(mid,f)
    if sg is None:return False
    # Positive observed values are impossible if all controls are <=0, and conversely.
    for direction in ((-sg,) if sg else (1,-1)):
        strict=False
        for p in conformal(left,right):
            x=controls(p,a,m,n)
            if e:
                y=controls(p,b,m,n)
                v=tuple(direction*(i*comb(7,b)+e*j*comb(7,a)) for i,j in zip(x,y))
            else:v=tuple(direction*i for i in x)
            if min(v)<0:break
            if v[0]>0 and v[-1]>0:strict=True
        else:
            if sg or strict:return True
    return False

@lru_cache(maxsize=8192)
def witness(left,mid,right,n=16):
    fs=tuple(f for f in features() if mid_sign(mid,f) is not None)
    if not conformal(left,right):
        return ['empty']
    proof=[]
    for m in range(n):
        best=next((f for f in fs if barrier(left,mid,right,m,n,f)),None)
        if best is None:return None
        proof.append(best)
    return [n,proof]

def check(w,rec):
    indices,cert=rec
    left,mid,right=pattern(w,indices)
    if cert==['empty']:
        assert not conformal(left,right)
        return 1
    n,fs=cert
    assert n in (16,32,64) and len(fs)==n and conformal(left,right)
    allowed=set(features())
    for m,f in enumerate(fs):
        f=tuple(f)
        if f[0]=='L':
            assert linear_barrier(left,mid,right,m,n,tuple(f[1:])),(w,m,f)
        else:
            assert f in allowed and barrier(left,mid,right,m,n,f),(w,m,f)
    return n

@lru_cache(maxsize=60000)
def linear_barrier(left,mid,right,m,n,lam):
    assert len(lam)==8 and all(type(v) is int for v in lam)
    signs=[s*v for s,v in zip(mid,lam)]
    if min(signs)<0 or max(signs)<=0:return False
    terms=[(d,v) for d,v in enumerate(lam) if v]
    for poly in conformal(left,right):
        jets=[(controls(poly,d,m,n),v) for d,v in terms]
        if any(sum(row[h]*v for row,v in jets)>0 for h in range(8)):return False
    return True
