"""Difference bounds from monotone derivative roots on interval boxes."""
from base62 import *
import root57 as root, marked57 as marked
from grid60 import grid
from contextlib import contextmanager
from functools import lru_cache
import ctypes,subprocess
import numpy as np

@lru_cache(maxsize=1)
def native():
    directory=tempfile.TemporaryDirectory();lib=Path(directory.name)/'rank.so'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',ROOT/'rank62.cpp','-o',lib],check=True)
    obj=ctypes.CDLL(str(lib))
    func=obj.rank62;func.argtypes=[ctypes.c_char_p,ctypes.POINTER(ctypes.c_int),ctypes.c_int]
    func.restype=ctypes.c_int
    return directory,obj,func

def propagate(w,matrix,rounds):
    assert matrix.shape==(28,28) and matrix.dtype==np.int32 and matrix.flags.c_contiguous
    assert np.abs(matrix.astype(np.int64)).max()<=65536 and 0<=rounds<=20
    return native()[2](w.encode(),matrix.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),rounds)

def constraints(w,l,h,q):
    lo=np.array(l[:28],dtype=np.int32);hi=np.array(h[:28],dtype=np.int32)
    initial=np.ascontiguousarray(hi[None,:]-lo[:,None])
    rr,cc=np.tril_indices(28);initial[rr,cc]=np.minimum(initial[rr,cc],0);np.fill_diagonal(initial,0)
    bounds=initial.copy()
    if not propagate(w,bounds,3):return [tuple([0]*33+[-1])]
    rows=[]
    for a,b in zip(*np.where(bounds<initial)):
        if a==b:continue
        row=[0]*34;row[a]=q;row[b]=-q;row[-1]=int(bounds[a,b]);rows.append(root.norm(row))
    return rows

@contextmanager
def enhanced(q):
    with grid(q):
        original=marked.model57
        def model(w,l,h,use):
            return root.Data(w,original(w,l,h,use).rows+constraints(w,l,h,q))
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
