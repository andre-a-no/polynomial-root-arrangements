"""Simultaneous necessary inequalities on normalized gaps and primitive differences."""
from base64_stage import *
from contextlib import contextmanager
import numpy as np
import blossom64 as bl,root57 as root,marked57 as marked,rank62,windows62,corner62,native63,tangent63
from grid60 import grid
def constraints(w,l,h,q):
    original=native63.distances(w,l,h);dist=original.copy();bad=[(0,)*33+(-1,)]
    if not rank62.propagate(w,dist,3):return bad
    lo,hi=native63.ranges(dist)
    if not native63.propagate(w,lo,hi,3,1):return bad
    # The quadrature and the reciprocal inequalities share the same intervals.
    if not windows62.native()[2](w.encode(),windows62.ptr(dist),windows62.ptr(lo),windows62.ptr(hi),2):return bad
    if not native63.propagate(w,lo,hi,2,1):return bad
    il=max(1,-int(dist[27,0]));ih=int(dist[0,27]);assert il<=ih
    D=dist.astype(np.int64)
    norm=np.where(D>=0,-((-D*bl.Q)//il),-((-D*bl.Q)//ih))
    norm=np.minimum(norm,bl.Q);norm[0,27]=bl.Q;norm[27,0]=-bl.Q
    refined=bl.native(w,norm,'bounds')
    if refined is None:return bad
    rows=tangent63.weighted(w,lo,hi)
    for i,j in zip(*np.where(refined<norm)):
        v=int(refined[i,j]);r=[0]*34;r[0]-=v;r[27]+=v;r[i]+=bl.Q;r[j]-=bl.Q;rows.append(root.norm(r))
    for a,b in zip(*np.where(dist<original)):
        if a!=b:
            r=[0]*34;r[a]=q;r[b]=-q;r[-1]=int(dist[a,b]);rows.append(root.norm(r))
    a,b,c=windows62.triples
    l1=-dist[b,a];h1=dist[a,b];l2=-dist[c,b];h2=dist[b,c]
    for sg,val,orig in ((1,lo[a,b,c],1024*l1//(l1+h2)),(-1,hi[a,b,c],(1024*h1+h1+l2-1)//(h1+l2))):
        imp=sg*(val-orig);idx=np.flatnonzero(imp>0)
        if len(idx)>220:idx=idx[np.lexsort((idx,-imp[idx]))[:220]]
        for k in idx:
            i,j,t=map(int,(a[k],b[k],c[k]));v=int(val[k]);r=[0]*34;r[i]=sg*(v-1024);r[j]=sg*1024;r[t]=-sg*v;rows.append(root.norm(r))
    return list(dict.fromkeys(rows))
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
