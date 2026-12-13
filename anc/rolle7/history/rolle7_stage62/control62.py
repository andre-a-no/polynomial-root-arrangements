"""Known rational septics, exact root isolation, quadrature and rank checks."""
from base62 import *
import rank62,windows62
from math import floor,ceil,comb
from fractions import Fraction as F
import random,sympy as sp,numpy as np

def known_words(limit):
    x=sp.symbols('x');rng=random.Random(626221);used=set()
    reference=[-4,-2,-1,0,1,2,4]
    while len(used)<limit:
        vector=[rng.randrange(-9,10) for _ in range(6)];vector.append(-sum(vector))
        length=sum(y*y for y in vector)
        if not length:continue
        slope=F(2*sum(u*v for u,v in zip(vector,reference)),length)
        roots=[u-slope*v for u,v in zip(reference,vector)]
        if len(set(roots))!=7:continue
        poly=sp.Poly.from_list([1],x,domain=sp.QQ)
        for t in roots:poly*=sp.Poly(x-t,x)
        pts=[]
        for d in range(7):
            pts.extend((F(a),F(b),d) for (a,b),m in poly.intervals(eps=sp.Rational(1,10**20)))
            poly=poly.diff()
        pts.sort()
        if len(pts)!=28 or any(b>=c for (a,b,d),(c,e,f) in zip(pts,pts[1:])):continue
        w=''.join(str(d) for a,b,d in pts)
        if min(w,w[::-1]) in used:continue
        used.add(min(w,w[::-1]));yield w,[(a,b) for a,b,_ in pts]
        yield w[::-1],[(-b,-a) for a,b,_ in pts[::-1]]

def run(limit=32):
    count=0;cells=0;ratios=0;distance=0;rows=0;uncertain_distance=uncertain_ratios=uncertain_rows=0
    weights=[41,216,27,272,27,216,41]
    for k in range(8):assert sum(F(v,840)*F(i,6)**k for i,v in enumerate(weights))==F(1,k+1)
    for w,pts in known_words(limit):
        count+=1
        for q,pad in [(512,0),(1024,27),(1024,270)]:
            lo=np.array([floor(a*q)-pad for a,b in pts],dtype=np.int32);hi=np.array([ceil(b*q)+pad for a,b in pts],dtype=np.int32)
            mat=np.ascontiguousarray(hi[None,:]-lo[:,None]);rr,cc=np.tril_indices(28);mat[rr,cc]=np.minimum(mat[rr,cc],0);np.fill_diagonal(mat,0)
            assert rank62.propagate(w,mat,3);cells+=1
            for i,(a,b) in enumerate(pts):
                for j,(c,d) in enumerate(pts):
                    assert q*(c-b)<=int(mat[i,j]);distance+=1
                    if i!=j and q*(d-a)>int(mat[i,j]):uncertain_distance+=1
            low=np.zeros((28,28,28),dtype=np.int32);high=np.zeros_like(low)
            ptr=windows62.ptr
            assert windows62.native()[2](w.encode(),ptr(mat),ptr(low),ptr(high),2)
            for i,j,k in zip(*windows62.triples):
                x,X=pts[i];y,Y=pts[j];z,Z=pts[k];l=int(low[i,j,k]);h=int(high[i,j,k])
                assert 1024*(Y-x)-l*(z-X)>=0 and h*(Z-x)-1024*(y-X)>=0;ratios+=1
                if 1024*(y-X)-l*(Z-x)<0 or h*(z-X)-1024*(Y-x)<0:uncertain_ratios+=1
            for row in windows62.constraints(w,lo,hi,q):
                lhs=row[-1]+sum(v*(b if v>=0 else a) for v,(a,b) in zip(row,pts));assert lhs>=0;rows+=1
                if row[-1]+sum(v*(a if v>=0 else b) for v,(a,b) in zip(row,pts))<0:uncertain_rows+=1
    assert (uncertain_distance,uncertain_ratios,uncertain_rows)==(0,0,0)
    return dict(rational_septics=limit,oriented_words=count,test_boxes=cells,absolute_difference_bounds=distance,triple_ratio_intervals=ratios,linear_inequalities=rows,quadrature_monomials=8,false_exclusions=0,difference_bounds_unresolved_by_isolation=uncertain_distance,ratio_bounds_unresolved_by_isolation=uncertain_ratios,rows_unresolved_by_isolation=uncertain_rows)

if __name__=='__main__':print(json.dumps(run()),flush=True)
