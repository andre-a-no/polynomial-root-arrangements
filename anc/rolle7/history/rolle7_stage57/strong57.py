from base57 import *
from support50 import full_rows
from shape_bounds50 import vectors
from functools import lru_cache
import numpy as np
BOX={}
def combine(w,A,E,b):
    A0,E0=full_rows(w);xs=[i for i,c in enumerate(w) if c=='2']
    ix=np.arange(27);z=np.array([(ix>=a)&(ix<h) for a,h in zip(xs,xs[1:])],dtype=np.int64)
    cuts=[(65536*np.array(dr)-val)@z for dr,val in zip(vectors(),b) if val>min(dr)*65536]
    a=np.vstack([A0,A,*cuts]);a=a[(a<0).any(1)]
    return np.unique(a//np.gcd.reduce(abs(a),axis=1)[:,None],axis=0),np.unique(np.vstack((E0,E)),axis=0)
def verified(ws):
    from verify53 import load_supports
    if not ws:return
    datas,_=load_supports(ws,set());BOX.update({w:combine(w,*v) for w,v in datas.items()})
@lru_cache(maxsize=1)
def inputs():
    from spectral53 import data
    from search53 import both_shapes
    return data(),both_shapes()
@lru_cache(maxsize=200)
def matrix(w):
    if w in BOX:return BOX[w]
    from regional52 import matrices
    from harmonic52 import new_rows
    ds,b=inputs();A,E=matrices(w);_,raw,_=json.loads(gzip.decompress(ds[w]))
    return combine(w,np.vstack((A,new_rows(w,raw))),E,b[w])
