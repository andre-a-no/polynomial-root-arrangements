"""Stand-alone lower bound. No assumed degree-six catalogue or exclusions."""
from pathlib import Path
import gzip
import json
from collections import Counter

R = Path(__file__).resolve().parent/'results'

def polynomial(cert):
    if 'roots' in cert:
        assert set(cert)=={'roots','denominator','boundaries'}
        roots=cert['roots']
        assert len(roots)==7 and all(type(r)==int for r in roots)
        a=[1]
        for r in roots:
            a=[u-r*v for u,v in zip(a+[0],[0]+a)]
    else:
        assert set(cert)=={'coefficients','denominator','boundaries'}
        a=cert['coefficients']
    assert len(a)==8 and all(type(x)==int for x in a) and a[0]
    return a

def check(w,cert):
    assert isinstance(w,str) and len(w)==28 and w<w[::-1]
    assert all(w.count(str(d))==7-d for d in range(7))
    a=polynomial(cert)
    q=cert['denominator']
    grid=cert['boundaries']
    assert type(q)==int and q>0 and len(grid)==29
    assert all(type(u)==int for u in grid) and all(u<v for u,v in zip(grid,grid[1:]))
    # q^7 P(t/q), descending coefficients. Derivatives have the same
    # signs at t as the respective derivatives of P at t/q.
    p=[c*q**i for i,c in enumerate(a)]
    for d in range(7):
        order=7-d
        symbol=str(d)
        sign=(-1 if p[0]<0 else 1)*(-1)**order
        for k,t in enumerate(grid):
            if k and w[k-1]==symbol:sign=-sign
            y=p[0]
            for c in p[1:]:y=y*t+c
            assert y*sign>0,(w,d,k)
        p=[(order-i)*v for i,v in enumerate(p[:-1])]

def validate():
    if not __debug__:raise RuntimeError('Assertions required')
    words=set()
    counts=Counter()
    with gzip.open(R/'witnesses.jsonl.gz','rt') as f:
        for w,cert in map(json.loads,f):
            check(w,cert)
            assert w not in words
            words.update([w,w[::-1]])
            counts['roots' if 'roots' in cert else 'coefficients']+=1
    assert len(words)==104792==2*sum(counts.values())
    assert sorted(words)==gzip.open(R/'positive.txt.gz','rt').read().splitlines()
    return dict(canonical=len(words)//2,oriented=len(words),sign_tests=(len(words)//2)*7*29,**counts)
if __name__=='__main__':print(validate())
