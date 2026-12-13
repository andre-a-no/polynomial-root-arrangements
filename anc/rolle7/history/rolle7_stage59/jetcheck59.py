"""Rebuild coefficients in the power basis over an exact multivariate rational ring."""
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

@lru_cache(1200)
def check_signs(program):
    m=1+max(abs(v)-1 for v in program)
    assert set(abs(v) for v in program)==set(range(1,m+1)) and len(program)<=7
    algebra,*gaps=ring(','.join('y'+str(i) for i in range(m)),QQ)
    coords=[algebra.zero]
    for gap in gaps:coords.append(coords[-1]+gap)
    def evaluate(coeff,x):
        v=algebra.zero
        for c in reversed(coeff):v=v*x+c
        return v
    def as_sign(z):
        sg=[1 if a>0 else -1 for a in z.values() if a]
        return (min(sg),max(sg)) if sg else (0,0)
    inside=[];pinned=[]
    for slot in range(m+1):
        a=coords[:slot]+coords[slot+1:]
        coeff=[algebra.one]
        for op in reversed(program):
            node=a[abs(op)-1]
            if op>0:
                coeff=[algebra.zero]+[v.quo_ground(QQ(i)) for i,v in enumerate(coeff,1)]
                coeff[0]=-evaluate(coeff,node)
            else:
                coeff=[v-node*u for v,u in zip([algebra.zero]+coeff,coeff+[algebra.zero])]
        at_x=[];at_nodes=[[] for _ in a]
        for d in range(7):
            at_x.append(as_sign(evaluate(coeff,coords[slot])))
            if slot==m:
                for j,q in enumerate(a):at_nodes[j].append(as_sign(evaluate(coeff,q)))
            coeff=[v*i for i,v in enumerate(coeff) if i]
        inside.append(at_x)
        if slot==m:pinned=at_nodes
    return inside,pinned
