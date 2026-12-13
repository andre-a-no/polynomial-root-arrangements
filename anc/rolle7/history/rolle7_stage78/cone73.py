"""Enumerate the two-point Taylor cones by signed maximal minors."""
from functools import lru_cache
from itertools import combinations
from math import comb,gcd

def determinant(rows):
    if not rows:return 1
    mat=[list(r) for r in rows];sign=1;prev=1
    for j in range(len(mat)-1):
        p=next((k for k in range(j,len(mat)) if mat[k][j]),None)
        if p is None:return 0
        if p!=j:
            mat[j],mat[p]=mat[p],mat[j];sign=-sign
        pivot=mat[j][j]
        for k in range(j+1,len(mat)):
            for h in range(j+1,len(mat)):
                num=mat[k][h]*pivot-mat[k][j]*mat[j][h]
                assert num%prev==0
                mat[k][h]=num//prev
        prev=pivot
    return sign*mat[-1][-1]

@lru_cache(maxsize=1)
def rays():
    out=set()
    for degree in range(8):
        for other in range(degree+1):
            for support in combinations(range(degree),other):
                support=(*support,degree)
                for vanish in combinations(range(degree),other):
                    matrix=[[comb(k,d) if k>=d else 0 for k in support] for d in vanish]
                    vec=[(-1)**j*determinant([row[:j]+row[j+1:] for row in matrix]) for j in range(other+1)]
                    if 0 in vec:continue
                    div=gcd(*vec)
                    coef=[0]*8
                    for k,v in zip(support,vec):coef[k]=v//div
                    one=[sum(comb(k,d)*coef[k] for k in range(d,8)) for d in range(8)]
                    for g in (1,-1):
                        jets=[g*c for c in coef+one]
                        pos=sum(1<<j for j,x in enumerate(jets) if x>0)
                        neg=sum(1<<j for j,x in enumerate(jets) if x<0)
                        out.add((pos,neg,tuple(jets[:8])))
    assert len(out)==4110
    return tuple(sorted(out))
