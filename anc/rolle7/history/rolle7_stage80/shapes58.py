"""Two prescribed abscissas in a rational direction polynomial."""
from itertools import combinations
from functools import reduce
from math import comb,gcd
from pathlib import Path
import json
import sympy as sp

def polynomials():
    polys=set()
    for k in range(1,8):
        for size in range(1,k+1):
            for nonzero in combinations(range(k),size):
                indices=(*nonzero,k)
                for vanish in combinations(range(k),size):
                    M=sp.Matrix([[comb(i,d) if i>=d else 0 for i in indices] for d in vanish])
                    null=M.nullspace()
                    if len(null)!=1 or not all(null[0]):continue
                    v=null[0];den=sp.ilcm(*(a.q for a in v));z=[0]*(k+1)
                    for i,a in zip(indices,v):z[i]=int(a*den)
                    if z[-1]<0:z=[-a for a in z]
                    polys.add(tuple(z))
        polys.add((0,)*k+(1,))
    return sorted(polys,key=lambda z:(len(z),z))

