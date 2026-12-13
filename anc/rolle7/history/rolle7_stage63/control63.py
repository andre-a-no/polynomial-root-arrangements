"""Exact positive controls with isolated roots, plus an algebraically independent sign check."""
from base63 import *
from fractions import Fraction as F
from math import floor,ceil,factorial
from collections import Counter
import numpy as np,random
import native63,tangent63,cone63,bridge63,windows62
from control62 import known_words
from support50 import full_rows
def support_subset(w):
    A,E=full_rows(w);rows=set()
    for r in np.vstack((E,-E,A)):
        v=list(map(int,r));ts=tuple((i,k) for i,k in enumerate([-v[0],*(a-b for a,b in zip(v,v[1:])),v[-1]]) if k)
        if ts and len(ts)<=9:rows.add(ts)
    return sorted(rows,key=lambda t:(len(t),max(abs(v) for i,v in t),t))[:280]
def check_ranges(pts,arr):
    S=1024
    for (i,j,k),(lo,hi) in zip(zip(*windows62.triples),arr):
        x,X=pts[i];y,Y=pts[j];z,Z=pts[k];l=int(lo);h=int(hi)
        assert S*(y-X)-l*(Z-x)>=0 and h*(z-X)-S*(Y-x)>=0
    return len(arr)
def check_numerators():
    from itertools import combinations
    rng=random.Random(6317);nchecks=0
    for n in range(2,8):
        for j in range(25):
            xs=sorted(rng.sample(range(-26,27),n));y=F(rng.randint(2*xs[0]+1,2*xs[-1]-1),2)
            rest=[u for u in xs if u!=y];own=int(len(rest)<n)
            left=[y-u for u in rest if u<y];right=[u-y for u in rest if u>y]
            if not left or not right:continue
            a=min(left);b=min(right);theta=a/(a+b);normalized=[(1-theta)*a/d for d in left]+[-theta*b/d for d in right]
            c=[F(1)]
            for u in xs:c=[c0-u*c1 for c0,c1 in zip([0]+c,c+[0])]
            # Exact Taylor coefficients around y, using the original polynomial.
            import math
            denom=F(1)
            for x in rest:denom*=y-x
            for k in range(1,len(rest)):
                e=sum(math.prod(t) for t in combinations(normalized,k));z=k+own
                exact=sum(math.comb(i,z)*v*y**(i-z) for i,v in enumerate(c) if i>=z)
                assert e*denom==exact*(a*b/(a+b))**k;nchecks+=1
    return nchecks
def run(count=20):
    nums=check_numerators();trows=ratios=charts=bridges=examples=boxes=0
    old=cone63.chartrows;cone63.chartrows=support_subset
    try:
        for w,pts in known_words(count):
            examples+=1
            for q,pad in [(512,0),(1024,63)]:
                l=[floor(x*q)-pad for x,X in pts];h=[ceil(X*q)+pad for x,X in pts]
                dist=native63.distances(w,l,h);assert native63.rank62.propagate(w,dist,3);low,high=native63.ranges(dist)
                assert native63.propagate(w,low,high,4,1);a,b,c=windows62.triples
                ratios+=check_ranges(pts,np.column_stack((low[a,b,c],high[a,b,c])))
                for row in tangent63.weighted(w,low,high):
                    assert row[-1]+sum(v*(x if v>=0 else X) for v,(x,X) in zip(row,pts))>=0
                    trows+=1
                boxes+=1
            a,b,c=windows62.triples
            cuts=[(int(i),int(j),int(k),int(low[i,j,k]),int(high[i,j,k])) for i,j,k in zip(a,b,c)]
            raw=cone63.render(w,cuts)
            arr=cone63.native(w,raw,'bounds');assert arr is not None;charts+=check_ranges(pts,arr)
            with bridge63.enhanced():arr=cone63.native(w,raw,'bounds')
            assert arr is not None;bridges+=check_ranges(pts,arr)
    finally:cone63.chartrows=old
    return dict(rational_septics=count,orientations=examples,boxes=boxes,reciprocal_polynomial_identities=nums,
                reciprocal_ratio_intervals=ratios,weighted_linear_rows=trows,chart_ratio_intervals=charts,
                chart_with_polynomial_ratio_intervals=bridges,false_exclusions=0)
if __name__=='__main__':print(json.dumps(run()),flush=True)
