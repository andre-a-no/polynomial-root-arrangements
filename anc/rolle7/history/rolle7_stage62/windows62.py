"""Constrain ratios of three marked positions using integrals over every admissible window."""
from base62 import *
import rank62,marked57 as marked,root57 as root
from grid60 import grid
from contextlib import contextmanager
from functools import lru_cache
import ctypes,subprocess
import numpy as np
from itertools import combinations
S=1024
@lru_cache(maxsize=1)
def native():
    directory=tempfile.TemporaryDirectory();lib=Path(directory.name)/'windows.so'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',ROOT/'windows62.cpp','-o',lib],check=True)
    obj=ctypes.CDLL(str(lib));func=obj.windows62;ptr=ctypes.POINTER(ctypes.c_int)
    func.argtypes=[ctypes.c_char_p,ptr,ptr,ptr,ctypes.c_int];func.restype=ctypes.c_int
    return directory,obj,func
def ptr(a):return a.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
triples=np.array(list(combinations(range(28),3)),dtype=np.int32).T
def constraints(w,l,h,q):
    lo=np.array(l[:28],dtype=np.int32);hi=np.array(h[:28],dtype=np.int32)
    original=np.ascontiguousarray(hi[None,:]-lo[:,None]);rr,cc=np.tril_indices(28)
    original[rr,cc]=np.minimum(original[rr,cc],0);np.fill_diagonal(original,0);dist=original.copy()
    if not rank62.propagate(w,dist,3):return [tuple([0]*33+[-1])]
    low=np.zeros((28,28,28),dtype=np.int32);high=np.zeros_like(low)
    if not native()[2](w.encode(),ptr(dist),ptr(low),ptr(high),2):return [tuple([0]*33+[-1])]
    rows=[]
    for a,b in zip(*np.where(dist<original)):
        if a!=b:
            r=[0]*34;r[a]=q;r[b]=-q;r[-1]=int(dist[a,b]);rows.append(root.norm(r))
    a,b,c=triples
    l1=np.maximum(0,-dist[b,a]);h1=dist[a,b];l2=np.maximum(0,-dist[c,b]);h2=dist[b,c]
    for sign,values,mask in ((1,low[a,b,c],low[a,b,c]>S*l1//(l1+h2)),(-1,high[a,b,c],high[a,b,c]<(S*h1+h1+l2-1)//(h1+l2))):
        for i,j,k,v in zip(a[mask],b[mask],c[mask],values[mask]):
            v=int(v);r=[0]*34;r[i]=sign*(v-S);r[j]=sign*S;r[k]=-sign*v;rows.append(root.norm(r))
    return rows
@contextmanager
def enhanced(q):
    with grid(q):
        original=marked.model57
        def model(w,l,h,use):return root.Data(w,original(w,l,h,use).rows+constraints(w,l,h,q))
        marked.model57=model
        try:yield
        finally:marked.model57=original
def search(w,q=1024,depth=5,rounds=7,sub=4):
    with enhanced(q):
        tree=marked.run(w,depth,rounds,sub)
        if tree:return [q,tree]
def replay(w,p):
    q,tree=p
    with enhanced(q):return marked.replay(w,tree)
