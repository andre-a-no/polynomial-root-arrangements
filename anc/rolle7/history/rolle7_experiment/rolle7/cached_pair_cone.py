"""Identical stage-nine constraints with cached, finite jet-sign tables.

Only the construction is accelerated. Certificate indices and integer
polynomials agree with jet_hermite.constraints('two', key) exactly.
"""
from functools import lru_cache
from . import jet_hermite as h, extrema_two_markers as two, primitive as p, polynomial_cone as pc

@lru_cache(maxsize=65536)
def choices(left,right):
    out=[]
    for r in range(3):
        for m in range(max(1,3-r),8-r):
            for a in range(1,m+1):
                b=m+1-a
                signs=[(-1)**b*left[r+k] for k in range(a)]
                signs.extend((-1)**(b-1-k)*right[r+k] for k in range(b))
                nonzero=set(signs)-{0}
                if len(nonzero)==1:out.append((r,a,b,nonzero.pop()))
    return tuple(out)

def constraints(key):
    E,B=two.constraints(key);B=list(B);seen={tuple(sorted(q.items())) for q in B}
    _,_,markers,first=h.unpack('two',key);gaps=tuple(v[2] for v in markers)
    jets,order=h.jets_and_order('two',key)
    for i in range(len(jets)):
        for j in range(i+1,len(jets)):
            left,right=(i,j) if order(i,j)>0 else (j,i)
            for r,a,b,sign in choices(jets[left],jets[right]):
                q=p.scale(h.difference(gaps,first,left,right,r,a,b),sign)
                tag=tuple(sorted(q.items()))
                if tag not in seen:seen.add(tag);B.append(q)
    return E,B

def solve(key,degree=4,seconds=.3,primal=False):
    E,B=constraints(key)
    for i,q in enumerate(B):
        if not q:
            cert={'degree':0,'terms':[['B',i+1,[0]*two.NV,1]]};h.verify('two',key,cert)
            return cert,0
    cert,status=(pc.solve_primal if primal else pc.solve)(E,B,two.NV,degree,seconds)
    if cert:h.verify('two',key,cert)
    return cert,status
