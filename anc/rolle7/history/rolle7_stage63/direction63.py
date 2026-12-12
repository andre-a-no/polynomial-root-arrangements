"""Certified signs of a direction on two complementary rays and the interval between anchors."""
from base63 import *
from math import comb,factorial
from functools import lru_cache
import check59
def sign(x):return (x>0)-(x<0)
def halve(row):
    n=len(row)-1;layers=[row]
    for j in range(n):layers.append([a+b for a,b in zip(layers[-1],layers[-1][1:])])
    return ([v[0]<<(n-i) for i,v in enumerate(layers)], [v[-1]<<i for i,v in enumerate(layers[::-1])])
def one_sign(row,depth=5):
    if min(row)>=0:return 1 if max(row)>0 else 0
    if max(row)<=0:return -1
    if depth==0 or row[0]*row[-1]<0:return 0
    a,b=halve(row)
    if a[-1]==0:return 0
    x=one_sign(a,depth-1)
    return x if x and one_sign(b,depth-1)==x else 0
@lru_cache(maxsize=10000)
def shape(poly,g):
    assert 2<=len(poly)<=8 and poly[-1]>0 and g in (-1,1)
    k=len(poly)-1;assert k<=4 or k==5 and g>0 or k==7 and g<0
    sectors=[[] for _ in range(3)];on=[[],[]]
    for d in range(7):
        a=[comb(j,d)*poly[j] for j in range(d,k+1)]
        if not a:
            for c in sectors+on:c.append((0,0))
            continue
        n=len(a)-1;b=[sum(comb(j,t)*a[j] for j in range(t,n+1)) for t in range(n+1)]
        middle=[sum(a[j]*comb(n-j,h-j) for j in range(h+1)) for h in range(n+1)]
        for idx,r in enumerate(([v*(-1)**j for j,v in enumerate(a)],middle,b)):
            beta=[v*(factorial(n)//comb(n,j)) for j,v in enumerate(r)]
            s=one_sign(beta);sectors[idx].append((s,s)if s else(-1,1))
        on[0].append((sign(a[0]),)*2);on[1].append((sign(b[0]),)*2)
    return k,('drop' if k==7 else 'finite'),sectors,on
def replay(w,p,known,full):
    typ,poly,g,anchors=p;assert typ=='direction'
    old=check59.tables
    def tab(mode,z,s):
        assert mode=='direction';return shape(tuple(z),s)
    check59.tables=tab
    try:return check59.replay(w,p,known,full)
    finally:check59.tables=old
def row(poly,g):
    k,mode,inside,on=shape(tuple(poly),g);arr=[k,2,int(mode=='drop')]
    for sect in [*inside,*on]:
        for a,b in sect:arr.extend(sorted((-g*a,-g*b)))
    return tuple(arr)
