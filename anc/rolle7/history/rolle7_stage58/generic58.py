"""Jet evaluation ranks with two distinct locations normalized to 0 and 1."""
from math import comb
from itertools import combinations_with_replacement
from functools import lru_cache
import sympy as sp

@lru_cache(1)
def check():
    pairs=[(0,1)]+[(d,e) for d in range(7) for e in range(d+2,7)]
    def row(d,z):
        return [comb(i,d)*z**(i-d) if i>=d else 0 for i in range(8)]
    def count(configurations):
        valid=absent=0
        for left,right in configurations:
            matrix=sp.Matrix([row(d,0) for d in left]+[row(d,1) for d in right])
            rank=matrix.rank()
            if rank==matrix.rows:
                valid+=1
            else:
                assert matrix[:,:7].rank()<rank,(left,right)
                absent+=1
        return [valid,absent]
    return {
        'two_collisions':count(combinations_with_replacement(pairs,2)),
        'collision_and_mark':count((ab,(d,)) for ab in pairs for d in range(7)),
        'two_marks':count(((d,),(e,)) for d in range(7) for e in range(7))
    }

if __name__=='__main__':
    print(check())
