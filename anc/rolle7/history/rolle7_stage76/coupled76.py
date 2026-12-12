"""Simultaneous root brackets and projective integral constraints in a branch tree."""
from contextlib import contextmanager
import numpy as np
from base76 import PARENT
import root57,rank62,marked57,native63,windows62
from grid60 import grid
from engine76 import contract
from cells73 import signature,linear_barrier,barrier,features
MODE=[('window76',1)]
def certified(w,data):
    seeds=[]
    for key,sg,end,fs in data:
        i,j,k=key;assert 0<=i<j<k<28 and sg in (-1,1) and 0<=end<=16
        a,b,c=(signature(w,t) for t in key)
        cells=range(end) if sg==1 else range(end,16)
        assert len(fs)==len(cells)
        for m,f in zip(cells,fs):
            if f[0]=='L':assert linear_barrier(a,b,c,m,16,tuple(f[1:]))
            else:assert tuple(f) in features() and barrier(a,b,c,m,16,tuple(f))
        seeds.append((tuple(key),sg,end))
    return seeds
def cuts(w,l,h,q,seeds):
    dist=native63.distances(w,l,h)
    bad=[(0,)*33+(-1,)]
    if not rank62.propagate(w,dist,3):return bad
    baseL,baseH=native63.ranges(dist)
    L,H=baseL.copy(),baseH.copy()
    for key,sg,end in seeds:
        if sg==1:L[key]=max(L[key],64*end)
        else:H[key]=min(H[key],64*end)
    a,b,c=windows62.triples
    if np.any(L[a,b,c]>H[a,b,c]) or not contract(w,L,H,MODE):return bad
    rows=[]
    for sg,values,delta in ((1,L,L-baseL),(-1,H,baseH-H)):
        gains=delta[a,b,c];ids=np.flatnonzero(gains>0)
        if len(ids)>180:ids=ids[np.lexsort((ids,-gains[ids]))[:180]]
        for k in ids:
            i,j,t=map(int,(a[k],b[k],c[k]));v=int(values[i,j,t]);row=[0]*34
            row[i]=sg*(v-1024);row[j]=sg*1024;row[t]=-sg*v;rows.append(root57.norm(row))
    return rows
@contextmanager
def enhanced(q,seeds):
    with rank62.enhanced(q):
        old=marked57.model57
        def model(w,l,h,use):return root57.Data(w,old(w,l,h,use).rows+cuts(w,l,h,q,seeds))
        marked57.model57=model
        try:yield
        finally:marked57.model57=old
def replay(w,record):
    data,q,tree=record
    seeds=certified(w,data)
    with enhanced(q,seeds):return marked57.replay(w,tree)
