"""Certified supporting inequalities for sums of consecutive roots at any derivative order."""
from functools import lru_cache
from pathlib import Path
from math import comb
import json
import numpy as np
from support66 import polynomial
ROOT=Path(__file__).resolve().parent
Q=8192
DEN=1<<35
def val(c,x):
    s=0
    for i,a in enumerate(reversed(c)):s=s*x+a*DEN**i
    return s
def enclosed(c,ab):
    # Bounds for DEN^degree times p(x/DEN), for ab[0]<=x<=ab[1].
    l=h=c[-1];scale=1
    for a in c[-2::-1]:
        scale*=DEN;v=(l*ab[0],l*ab[1],h*ab[0],h*ab[1]);l=min(v)+a*scale;h=max(v)+a*scale
    return l,h
def shape(n,j,xs):
    k=len(xs);assert 2<=k<=n-j and xs[-1]<0 and all(a<b for a,b in zip(xs,xs[1:]))
    f=[comb(n-k+b,j)*v for b,v in enumerate(polynomial(xs))]
    numer=[]
    for i in range(k):
        numer.append([comb(n-k+b,j)*v for b,v in enumerate(polynomial(xs[:i]+xs[i+1:]))])
    return f,numer
def rows_at(n,j,xs,intervals):
    k=len(xs);f,nn=shape(n,j,xs);d=[i*v for i,v in enumerate(f) if i]
    assert len(intervals)==k and all(a[1]<b[0] for a,b in zip(intervals,intervals[1:]))
    upper=[0]*k;out=[]
    for p,(a,b) in enumerate(reversed(intervals),1):
        assert a<b and val(f,a)*val(f,b)<0
        lo,hi=enclosed(d,(a,b))
        if lo<=0<=hi:return
        for i,poly in enumerate(nn):
            l,h=enclosed(poly,(a,b))
            ub=max(-((-Q*x)//y) for x in (l,h) for y in (lo,hi))
            upper[i]+=min(Q,ub)
        assert min(upper)>=0
        prefix=0;suf=[p*Q]
        for x in sorted(upper):
            prefix+=x;suf.append(max(0,p*Q-prefix))
        suf.append(0);out.append(tuple(a-b for a,b in zip(suf,suf[1:])))
    return out
@lru_cache(None)
def tables():
    raw=json.loads((ROOT/'blockrows.json').read_text())
    return {tuple(map(int,key.split(','))):np.asarray(rows,dtype=np.int64) for key,rows in raw.items()}
@lru_cache(None)
def check_tables():
    defs=json.loads((ROOT/'blockref.json').read_text())
    expected={}
    for n,j,xs,br in defs:
        for p,row in enumerate(rows_at(n,j,xs,br),1):expected.setdefault((n,j,len(xs),p),set()).add(row)
    data=tables();assert set(data)==set(expected)
    for k,sub in expected.items():assert np.array_equal(data[k],np.array(sorted(sub),dtype=np.int64))
    return sum(map(len,expected.values()))
def localrows(w,l,h):
    from root57 import roots
    allrows=[];lo=np.asarray(l,dtype=np.int64);hi=np.asarray(h,dtype=np.int64)
    for (n,j,k,p),A in tables().items():
        orig=roots(w,n);child=roots(w,n-j)
        for flip in (False,True):
            x=(orig[::-1] if flip else orig)[:k+1];ix=np.asarray(x);sign=-1 if flip else 1
            ys=(child[::-1] if flip else child)[k-p:k]
            L=lo[ix];H=hi[ix];v=np.column_stack((L,H,L+H))
            ids=sorted(set(np.argmax(sign*(A@v),axis=0).tolist()))
            for i in ids:
                r=[0]*34
                for y in ys:r[y]+=sign*Q
                for t,b in zip(x,A[i]):r[t]-=sign*int(b)
                allrows.append(tuple(r))
    return allrows
from contextlib import contextmanager
@contextmanager
def enhanced(q):
    import marked57 as md,root57 as rt,rank62
    with rank62.enhanced(q):
        old=md.model57
        def model(w,l,h,use):return rt.Data(w,old(w,l,h,use).rows+localrows(w,l,h))
        md.model57=model
        try:yield
        finally:md.model57=old
def search(w,q=1024,depth=4,rounds=6,sub=3):
    import marked57 as md
    with enhanced(q):
        t=md.run(w,depth,rounds,sub)
        if t:return [q,t]
def replay(w,p):
    import marked57 as md
    with enhanced(p[0]):return md.replay(w,p[1])
