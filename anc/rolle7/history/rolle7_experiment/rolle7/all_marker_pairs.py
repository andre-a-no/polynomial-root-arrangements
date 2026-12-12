"""All 91 unordered pairs of the fourteen missing derivative-root types.

The mathematical constraints are unchanged from stages 8--9. This module
widens the finite signature inventory, without modifying old saved keys.
"""
from itertools import combinations
from . import extrema_marker as one, extrema_two_markers as two, anchor_model as am

PAIRS=tuple(combinations(one.TYPES,2))
NEW_PAIRS=tuple(pair for pair in PAIRS if pair not in two.PAIRS)
freeze=two.freeze
canon=two.canon
reflected=two.reflected

def pair_reflected(pair):
    return tuple(sorted((j,6-j-i) for j,i in pair))

def family(key):
    pair=tuple(v[:2] for v in freeze(key)[2])
    return min(pair,pair_reflected(pair))

FAMILIES=tuple(sorted({min(pair,pair_reflected(pair)) for pair in NEW_PAIRS}))

def signatures(word,pairs=NEW_PAIRS):
    """Canonical keys, with a shared orientation choice for every pair.

    The quartic tail has length ten and odd multiplicities of two symbols,
    hence cannot equal its reversal. It alone decides lexicographic
    canonicalization, before the signs or selected marker types are read.
    The requested pair set must be closed under reflection.
    """
    tail,_=am.signature(word)
    if tail>tail[::-1]:word=word[::-1]
    keys=one.signatures(word);base={k[2:4]:k for k in keys}
    positions={(j,i):p for j in (1,2,4,5) for i,p in enumerate(k for k,c in enumerate(word) if c==str(j))}
    tail,z=keys[0][:2]
    for left,right in pairs:
        yield tail,z,(tuple(base[left][2:]),tuple(base[right][2:])),int(positions[right]<positions[left])

def signatures_independent(word,pairs=NEW_PAIRS):
    """Unoriented construction and individual reflection, for cross-checks."""
    base={k[2:4]:k for k in one.signatures(word)}
    pos=[[i for i,c in enumerate(word) if c==str(j)] for j in range(7)]
    for pair in pairs:
        a,b=pair;tail,z=base[a][:2]
        yield canon((tail,z,(tuple(base[a][2:]),tuple(base[b][2:])),int(pos[b[0]][b[1]]<pos[a[0]][a[1]])))
