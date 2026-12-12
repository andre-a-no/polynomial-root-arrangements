"""Logarithmic derivative sign constraints on scale-invariant root ratios."""
from base63 import *
import rank62,windows62,marked57 as marked,root57 as root
import numpy as np,ctypes,subprocess
from contextlib import contextmanager
from functools import lru_cache
from grid60 import grid
S=1024
@lru_cache(maxsize=1)
def native():
    directory=tempfile.TemporaryDirectory();lib=Path(directory.name)/'reciprocal.so'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',ROOT/'reciprocal63.cpp','-o',lib],check=True)
    obj=ctypes.CDLL(str(lib));func=obj.reciprocal;ptr=ctypes.POINTER(ctypes.c_int)
    func.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int,ctypes.c_int];func.restype=ctypes.c_int
    return directory,obj,func
def propagate(w,low,high,rounds=5,chains=1):
    return native()[2](w.encode(),windows62.ptr(low),windows62.ptr(high),rounds,chains)
def distances(w,l,h):
    lo=np.array(l[:28],dtype=np.int32);hi=np.array(h[:28],dtype=np.int32)
    initial=np.ascontiguousarray(hi[None,:]-lo[:,None]);rr,cc=np.tril_indices(28);initial[rr,cc]=np.minimum(initial[rr,cc],0);np.fill_diagonal(initial,0)
    return initial
def ranges(dist):
    a,b,c=windows62.triples
    lo=np.zeros((28,28,28),np.int32);hi=np.full_like(lo,S)
    l1=-dist[b,a];h1=dist[a,b];l2=-dist[c,b];h2=dist[b,c]
    lo[a,b,c]=S*l1//(l1+h2);hi[a,b,c]=(S*h1+h1+l2-1)//(h1+l2)
    return lo,hi
def constraints(w,l,h,q):
    original=distances(w,l,h);dist=original.copy();bad=[(0,)*33+(-1,)]
    if not rank62.propagate(w,dist,3):return bad
    low,high=ranges(dist);lo,hi=low.copy(),high.copy()
    if not propagate(w,lo,hi,4,1):return bad
    rows=[]
    for a,b in zip(*np.where(dist<original)):
        if a!=b:
            r=[0]*34;r[a]=q;r[b]=-q;r[-1]=int(dist[a,b]);rows.append(root.norm(r))
    a,b,c=windows62.triples
    # Retain strongest bounds first, avoiding thousands of almost identical rows.
    for sign,values,delta in ((1,lo,lo-low),(-1,hi,high-hi)):
        gains=delta[a,b,c];ids=np.flatnonzero(gains>0)
        if len(ids)>220:ids=ids[np.lexsort((ids,-gains[ids]))[:220]]
        for k in ids:
            i,j,t=map(int,(a[k],b[k],c[k]));v=int(values[i,j,t]);r=[0]*34
            r[i]=sign*(v-S);r[j]=sign*S;r[t]=-sign*v;rows.append(root.norm(r))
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
