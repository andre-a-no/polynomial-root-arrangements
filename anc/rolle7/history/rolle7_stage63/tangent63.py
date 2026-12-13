"""Weighted Cauchy bounds for logarithmic derivatives evaluated at any marker."""
from base63 import *
import numpy as np
import root57 as root,marked57 as marked,rank62,native63
from grid60 import grid
from contextlib import contextmanager
from functools import lru_cache
S=1024
@lru_cache(maxsize=256)
def rules(w):
    rs=[]
    for n in range(2,8):
        xs=[i for i,c in enumerate(w) if int(c)==7-n]
        for y in range(28):
            left=tuple(i for i in xs if i<y);right=tuple(i for i in xs if i>y)
            if not left or not right:continue
            own=int(y in xs);target=n-1-own
            ys=[i for i,c in enumerate(w) if int(c)==7-target]
            sign=0 if y in ys else 1-2*((len(right)+sum(i>y for i in ys))%2)
            rs.append((y,left,right,sign))
    return rs
def weighted(w,lo,hi):
    rows=[]
    for y,left,right,sign in rules(w):
        a,b=left[-1],right[0]
        lv=[(S-int(hi[u,a,y]),S-int(lo[u,a,y])) for u in left[:-1]]+[(S,S)]
        rv=[(S,S)]+[(int(lo[y,b,u]),int(hi[y,b,u])) for u in right[1:]]
        for s,indices,weights,opposite,neighbor in ((1,left,lv,rv,b),(-1,right,rv,lv,a)):
            if s*sign>0:continue
            bound=sum(v for _,v in opposite)
            for vec in (tuple((u+v+1)//2 for u,v in weights),tuple(v for _,v in weights)):
                total=S*sum(vec)**2;row=[0]*34;row[y]=s*(total+bound*sum(v*v for v in vec));row[neighbor]=-s*total
                for u,v in zip(indices,vec):row[u]=-s*bound*v*v
                rows.append(root.norm(row))
    return list(dict.fromkeys(rows))
def constraints(w,l,h,q):
    original=native63.distances(w,l,h);dist=original.copy();bad=[(0,)*33+(-1,)]
    if not rank62.propagate(w,dist,3):return bad
    lo,hi=native63.ranges(dist)
    if not native63.propagate(w,lo,hi,4,1):return bad
    rows=weighted(w,lo,hi)
    for a,b in zip(*np.where(dist<original)):
        if a!=b:
            r=[0]*34;r[a]=q;r[b]=-q;r[-1]=int(dist[a,b]);rows.append(root.norm(r))
    return rows
@contextmanager
def enhanced(q):
    with grid(q):
        old=marked.model57
        def model(w,l,h,use):return root.Data(w,old(w,l,h,use).rows+constraints(w,l,h,q))
        marked.model57=model
        try:yield
        finally:marked.model57=old
def search(w,q=1024,depth=4,rounds=5,sub=3):
    with enhanced(q):
        tree=marked.run(w,depth,rounds,sub)
        if tree:return [q,tree]
def replay(w,p):
    q,tree=p
    with enhanced(q):return marked.replay(w,tree)
