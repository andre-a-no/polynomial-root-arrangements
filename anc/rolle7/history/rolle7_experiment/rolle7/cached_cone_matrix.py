"""The same exact coefficient matrix as polynomial_cone.build, with reuse.

Only immutable coefficient tuples are cached. Constraint order and certificate
indices are unchanged. Final identities use the original verifier.
"""
from fractions import Fraction
from functools import lru_cache
from scipy.sparse import hstack
from . import polynomial_cone as pc

@lru_cache(maxsize=8192)
def block(terms, nv, degree):
    if any(Fraction(c).denominator != 1 for mon, c in terms):
        raise ValueError('Uncleared coefficient')
    sign = 1 if terms[0][1] > 0 else -1
    canonical = tuple((mon, int(c) * sign) for mon, c in terms)
    matrix, multipliers = pc.polynomial_block(canonical, nv, degree)
    return (matrix if sign > 0 else -matrix), multipliers

def build(E, B, nv, degree):
    blocks, labels, bounds = [], [], []
    for kind, polys in (('E', E), ('B', [{(0,) * nv: 1}] + B)):
        for index, poly in enumerate(polys):
            if not poly or sum(next(iter(poly))) > degree:
                continue
            matrix, multipliers = block(tuple(sorted(poly.items())), nv, degree)
            blocks.append(matrix)
            labels.extend((kind, index, mon) for mon in multipliers)
            bounds.extend([(None, None) if kind == 'E' else (0, None)] * len(multipliers))
    return hstack(blocks, format='csc'), labels, bounds
