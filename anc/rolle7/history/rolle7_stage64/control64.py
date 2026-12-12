"""Rational controls for all necessary inequalities and Bernstein identities."""
from base64_stage import *
from fractions import Fraction as F
from math import floor,ceil,comb,prod
import numpy as np,random
import blossom64 as bl,combo64 as combo
from control62 import known_words
def identities():
    from itertools import combinations
    r=random.Random(640409);tested=0
    for _ in range(24):
        xs=sorted(r.sample(range(-35,36),7));a,b=sorted(r.sample(range(-40,41),2))
        poly=[F(1)]
        for x in xs:poly=[v-x*u for v,u in zip([0]+poly,poly+[0])]
        def evalp(co,v):return sum(u*v**i for i,u in enumerate(co))
        H={7:poly}
        for n in range(7,0,-1):H[n-1]=[v*j/n for j,v in enumerate(H[n]) if j]
        for n in range(1,8):
            left=[sum(comb(j,k)*evalp(H[n-k],a)*(b-a)**k for k in range(j+1)) for j in range(n+1)]
            for j in range(n+1):
                right=sum(comb(n-j,k)*evalp(H[n-k],b)*(a-b)**k for k in range(n-j+1))
                assert left[j]==right;tested+=1
                if n==7:
                    polar=sum(prod((b if i in ids else a)-v for i,v in enumerate(xs)) for ids in combinations(range(n),j))
                    assert polar==comb(n,j)*left[j];tested+=1
    return tested
def run():
    tested=identities();count=0;distance=0;nrows=0
    for w,pts in known_words(12):
        # The two extreme marks are rational roots of the input polynomial.
        assert pts[0][0]==pts[0][1] and pts[-1][0]==pts[-1][1]
        width=pts[-1][0]-pts[0][0];normalized=[((a-pts[0][0])/width,(b-pts[0][0])/width) for a,b in pts]
        for pad in (0,117):
            d=bl.matrix(w,[])
            for i,(l,h) in enumerate(normalized):
                for j,(a,b) in enumerate(normalized):
                    if i!=j:d[i,j]=min(d[i,j],ceil(bl.Q*(b-l))+pad)
            result=bl.native(w,d,'bounds');assert result is not None
            for i,(l,h) in enumerate(normalized):
                for j,(a,b) in enumerate(normalized):
                    if i!=j:assert bl.Q*(b-l)<=int(result[i,j]);distance+=1
            q=1024;l=[floor(a*q)-pad for a,b in pts];h=[ceil(b*q)+pad for a,b in pts]
            for row in combo.constraints(w,l,h,q):
                value=row[-1]+sum(v*(a if v>=0 else b)for v,(a,b) in zip(row,pts))
                assert value>=0;nrows+=1
            count+=1
    return dict(rational_septics=12,orientations=24,test_boxes=count,bernstein_identities=tested,normalized_pair_bounds=distance,joint_inequalities=nrows,false_exclusions=0)
if __name__=='__main__':print(json.dumps(run()),flush=True)
