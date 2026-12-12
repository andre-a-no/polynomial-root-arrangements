"""Necessary confluent divided-difference signs for shared septic jets.

All inequalities are derived from exact two-node Hermite identities. Search
failures are not certificates. Existing stage-eight constraint order is retained.
"""
from functools import lru_cache
from fractions import Fraction
from math import comb, factorial
from . import primitive as p, polynomial_cone as pc
from . import extrema_marker as one, extrema_two_markers as two


def module(mode):
    if mode == 'one': return one
    if mode == 'two': return two
    raise ValueError('Unknown geometry')


def unpack(mode, key):
    key = module(mode).freeze(key)
    if mode == 'one':
        tail, z, j, i, gap, side, sg = key
        return tail, z, ((j, i, gap, side, sg),), 0
    return key


@lru_cache(maxsize=16)
def geometry(gaps, first):
    from flint import fmpq_mpoly_ctx
    nv = 5 + len(gaps)
    ctx = fmpq_mpoly_ctx.get(tuple('j'+str(i) for i in range(nv))+('x',))
    *G, x = ctx.gens(); zero = ctx.constant(0)
    labels = [('end', 0)]
    permutation = (0,) if len(gaps) == 1 else (first, 1-first)
    for k in range(5):
        labels.extend(('point', i) for i in permutation if gaps[i] == k)
        labels.append(('root', k) if k < 4 else ('end', 1))
    coordinates = [zero]
    for g in G: coordinates.append(coordinates[-1]+g)
    roots = [None]*4; markers = [None]*len(gaps)
    for (kind, i), v in zip(labels, coordinates):
        if kind == 'root': roots[i] = v
        if kind == 'point': markers[i] = v
    Q = ctx.constant(1)
    for root in roots: Q *= x-root
    H = Q.integral('x').integral('x').integral('x')
    coefficients = [ctx.from_dict({m[:-1]+(0,): c for m, c in H.to_dict().items() if m[-1] == i}) for i in range(8)]
    return ctx, coefficients, [zero]+roots+[sum(roots, zero)/4]+markers+[coordinates[-1]]


@lru_cache(maxsize=10000)
def difference(gaps, first, i, j, r, a, b):
    """Primitive coefficient vector of [t^a,u^b] H^(r), positive scaling only."""
    m = a+b-1
    if not (a >= 1 and b >= 1 and 3 <= r+m <= 7):
        raise ValueError('Integration constants must cancel')
    ctx, coefficients, nodes = geometry(gaps, first)
    t, u = nodes[i], nodes[j]; value = ctx.constant(0)
    for ell in range(m, 8-r):
        h = sum((comb(a+q-1,q)*comb(b+ell-m-q-1,ell-m-q)*t**q*u**(ell-m-q)
                 for q in range(ell-m+1)), ctx.constant(0))
        value += (factorial(ell+r)//factorial(ell))*coefficients[ell+r]*h
    raw = p.primitive({tuple(int(e) for e in mon[:-1]): Fraction(int(c.p), int(c.q)) for mon,c in value.to_dict().items()})
    if raw:
        common = tuple(min(mon[k] for mon in raw) for k in range(5+len(gaps)))
        raw = {tuple(a-b for a,b in zip(mon,common)): c for mon,c in raw.items()}
    return raw


def jets_and_order(mode, key):
    tail,z,markers,first = unpack(mode,key)
    pos = [[i for i,c in enumerate(tail) if c == str(j)] for j in range(4)]
    mean = pos[3][0]
    jets = [(1,0,-1,1,-1,1,-1)]
    for i in range(4):
        jets.append(tuple(z[3*i:3*i+3])+(0,)+tuple((-1)**sum(v>pos[0][i] for v in pos[j]) for j in range(1,4)))
    jets.append(tuple(z[12:15])+tuple((-1)**sum(v>mean for v in pos[j]) for j in range(3))+(0,))
    jets.extend(marker[4] for marker in markers)
    jets.append((-1,0,1,1,1,1,1))
    def order(i,j):
        if i == 0 or j == len(jets)-1: return 1
        if j >= 6:
            point = j-6
            if i >= 6: return 1 if first == i-6 else -1
            if i == 5: return markers[point][3]
            return 1 if markers[point][2] >= i else -1
        if j == 5: return 1 if mean > pos[0][i-1] else -1
        return 1
    return jets,order


def specifications(mode,key):
    jets, order = jets_and_order(mode,key)
    for i in range(len(jets)):
        for j in range(i+1,len(jets)):
            left,right = (i,j) if order(i,j)>0 else (j,i)
            for r in range(3):
                for m in range(max(1,3-r),8-r):
                    for a in range(1,m+1):
                        b=m+1-a
                        signs = [(-1)**b*jets[left][r+k] for k in range(a)]
                        signs.extend((-1)**(b-1-k)*jets[right][r+k] for k in range(b))
                        nonzero = set(signs)-{0}
                        if len(nonzero)==1:
                            yield left,right,r,a,b,nonzero.pop()


def constraints(mode,key):
    E,B = module(mode).constraints(key)
    B=list(B); seen={tuple(sorted(q.items())) for q in B}
    _,_,markers,first = unpack(mode,key); gaps=tuple(v[2] for v in markers)
    for i,j,r,a,b,sign in specifications(mode,key):
        q=p.scale(difference(gaps,first,i,j,r,a,b),sign)
        tag=tuple(sorted(q.items()))
        if tag not in seen: seen.add(tag); B.append(q)
    return E,B


def verify(mode,key,certificate):
    pc.verify(*constraints(mode,key),module(mode).NV,certificate)


def solve(mode,key,degree=5,seconds=1,primal=False):
    E,B=constraints(mode,key); nv=module(mode).NV
    for i,q in enumerate(B):
        if not q:
            cert={'degree':0,'terms':[['B',i+1,[0]*nv,1]]}
            pc.verify(E,B,nv,cert)
            return cert,0
    return (pc.solve_primal if primal else pc.solve)(E,B,nv,degree,seconds)
