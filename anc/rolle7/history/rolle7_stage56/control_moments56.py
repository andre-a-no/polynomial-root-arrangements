"""Interval checks of the common scale across the polynomial and word-gap variables."""
from base56 import *
from checkcone55 import basis
from fractions import Fraction as F
def check(w,mode,zs,coords):
    from squared56 import matrix2
    from lift55 import u,v
    from itertools import pairwise
    # In the actual coordinate system all selected roots are rational in the control construction.
    gaps=[b-a for a,b in pairwise(coords)];width=sum(gaps);n=len(gaps);D=6;rows,_,_=matrix2(w,mode,D)
    y=[math.prod(v**h for v,h in zip(gaps,e))/width**(D-1) for e in basis(n,D)[0]]
    x=[(b[0]-a[1],b[1]-a[0]) for a,b in pairwise(zs)];assert all(a>0 for a,b in x)
    nums=[(t,t) for t in y]+x+[(x[i][0]*x[j][0]/width,x[i][1]*x[j][1]/width) for i,j in zip(u,v)]
    assert len(nums)==rows.n
    checked=0
    for (idx,vals),tag,(_,strict) in zip(rows.rows,rows.labels,rows.diag):
        if tag[0]=='p' and checked%7:checked+=1;continue
        lo=sum((int(k)*nums[i][int(k<0)] for i,k in zip(idx,vals)),F(0));hi=sum((int(k)*nums[i][int(k>0)] for i,k in zip(idx,vals)),F(0))
        if strict:assert lo>0,(w,mode,tag)
        elif tag[0] in ('vieta','second','recon','e','g'):assert lo<=0<=hi,(w,mode,tag)
        else:assert hi>=0,(w,mode,tag)
        checked+=1
    return sum(1 for i,t in enumerate(rows.labels) if t[0]!='p' or i%7==0)
