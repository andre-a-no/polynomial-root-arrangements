"""Exact simple divided differences on three or more existing marker nodes.

All new inequalities have degree at most four in positive gaps. If all
sampled derivative values vanish, an equality is added instead. Old
certificate indices are retained as prefixes of both E and B.
"""
from functools import lru_cache
from itertools import combinations
from fractions import Fraction
from math import factorial
from . import jet_hermite as h, cached_pair_cone as fast, primitive as p, polynomial_cone as pc

@lru_cache(maxsize=16)
def subsets(n,size):return tuple(combinations(range(n),size))

@lru_cache(maxsize=65536)
def applicable(signs,min_size,max_size):
    out=[]
    for size in range(min_size,max_size+1):
        for subset in subsets(len(signs),size):
            nonzero={(-1)**(size-1-i)*signs[node] for i,node in enumerate(subset)}-{0}
            if len(nonzero)<=1:out.append((subset,next(iter(nonzero)) if nonzero else 0))
    return tuple(out)

def specifications(mode,key):
    jets,order=h.jets_and_order(mode,key);ranks=[0]*len(jets)
    for i in range(len(jets)):
        for j in range(i+1,len(jets)):
            ranks[j if order(i,j)>0 else i]+=1
    if sorted(ranks)!=list(range(len(jets))):raise ValueError('Inconsistent node order')
    ordered=tuple(sorted(range(len(jets)),key=lambda i:ranks[i]))
    for r in range(3):
        lo=max(3,4-r);hi=min(len(jets),8-r)
        for positions,sign in applicable(tuple(jets[i][r] for i in ordered),lo,hi):
            # The polynomial divided difference is symmetric in its nodes.
            yield r,tuple(sorted(ordered[i] for i in positions)),sign

@lru_cache(maxsize=4096)
def difference(gaps,first,r,subset):
    m=len(subset)-1
    if len(subset)<3 or len(set(subset))!=len(subset) or not 3<=r+m<=7:raise ValueError('Invalid divided difference')
    ctx,coefficients,nodes=h.geometry(gaps,first);zero=ctx.constant(0);D=7-r-m
    complete=[ctx.constant(1)]+[ctx.constant(0) for _ in range(D)]
    for index in subset:
        t=nodes[index]
        for d in range(1,D+1):complete[d]+=t*complete[d-1]
    value=sum(((factorial(ell+r)//factorial(ell))*coefficients[ell+r]*complete[ell-m] for ell in range(m,8-r)),zero)
    raw=p.primitive({tuple(int(e) for e in mon[:-1]):Fraction(int(c.p),int(c.q)) for mon,c in value.to_dict().items()})
    if raw:
        common=tuple(min(mon[i] for mon in raw) for i in range(5+len(gaps)))
        raw={tuple(a-b for a,b in zip(mon,common)):c for mon,c in raw.items()}
    return raw

def eqtag(q):
    return min(tuple(sorted(q.items())),tuple(sorted((m,-c) for m,c in q.items())))

def constraints(mode,key,original=False):
    E,B=fast.constraints(key) if mode=='two' and not original else h.constraints(mode,key)
    E=list(E);B=list(B);seenE={eqtag(q) for q in E};seenB={tuple(sorted(q.items())) for q in B}
    _,_,markers,first=h.unpack(mode,key);gaps=tuple(marker[2] for marker in markers)
    for r,subset,sign in specifications(mode,key):
        q=difference(gaps,first,r,subset)
        if sign==0:
            tag=eqtag(q)
            if q and tag not in seenE:seenE.add(tag);E.append(q)
        else:
            q=p.scale(q,sign);tag=tuple(sorted(q.items()))
            if tag not in seenB:seenB.add(tag);B.append(q)
    return E,B

def verify(mode,key,cert):pc.verify(*constraints(mode,key,original=True),h.module(mode).NV,cert)

def numerical_inequalities(B):
    # Positive-coefficient polynomials are positive combinations of the
    # coordinate monomials already supplied by B[virtual index 0] = 1.
    # Empty placeholders preserve certificate indices; build skips them.
    return [{} if q and all(c>=0 for c in q.values()) else q for q in B]

def solve(mode,key,degree=4,seconds=.4,primal=False,prune_positive=False):
    E,B=constraints(mode,key);nv=h.module(mode).NV
    for i,q in enumerate(B):
        if not q:
            cert={'degree':0,'terms':[['B',i+1,[0]*nv,1]]};verify(mode,key,cert);return cert,0
    searchB=numerical_inequalities(B) if prune_positive else B
    cert,status=(pc.solve_primal if primal else pc.solve)(E,searchB,nv,degree,seconds)
    if cert:verify(mode,key,cert)
    return cert,status
