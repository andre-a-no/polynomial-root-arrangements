"""Find an exact regular sextic in a linear space defined by zero jets at 0 and 1."""
from functools import lru_cache
from math import comb
import random
import sympy as sp

@lru_cache(None)
def regular(kinds):
    if any(d>=6 for d in kinds):return False
    rows=[[comb(j,d)*a**(j-d) if j>=d else 0 for j in range(7)] for a,d in enumerate(kinds) if d>=0]
    basis=sp.Matrix(rows).nullspace() if rows else [sp.eye(7)[:,i] for i in range(7)]
    if not any(v[6] for v in basis):return False
    rng=random.Random(59731)
    x=sp.symbols('x')
    for _ in range(4):
        coeff=sum((v*rng.randint(1,10000) for v in basis),sp.zeros(7,1))
        if not coeff[6]:continue
        common=sp.Poly(1,x,modulus=1009)
        h=sp.Poly.from_list(list(reversed(coeff)),x,domain='QQ').clear_denoms(convert=True)[1].set_modulus(1009)
        if h.degree()!=6:continue
        for d in range(6):
            common*=h;h=h.diff()
        if common.gcd(common.diff()).degree()==0:return True
    return False
