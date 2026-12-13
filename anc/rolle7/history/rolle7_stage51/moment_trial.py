from base51 import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,vstack
from marker49 import get
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
@lru_cache(maxsize=1)
def slots():return np.triu_indices(27)
def productmat(rows,v):
    a,b=slots();out=rows[:,a]*v[b]+rows[:,b]*v[a];out[:,a==b]//=2
    return out
def variance(w):
    rows=[];a,b=slots()
    for d in range(6):
        x=[i for i,c in enumerate(w) if int(c)==d];y=[i for i,c in enumerate(w) if int(c)==d+1];n=len(x)
        def pair_sq(ids):
            res=np.zeros(len(a),dtype=np.int64)
            for u,v in combinations(ids,2):
                use=(u<=a)&(b<v);res[use]+=1+(a[use]!=b[use]).astype(int)
            return res
        row=n*n*pair_sq(y)-(n-1)*(n-2)*pair_sq(x)
        if np.any(row):rows.append(row//np.gcd.reduce(abs(row)))
    return np.array(rows)
def lift(w,wide=0):
    A,E=get(w);d=27;identity=np.eye(d,dtype=np.int64)
    es=np.vstack([productmat(E,s) for s in identity]+[variance(w)])
    factors=[np.ones(27,dtype=np.int64)]
    points=[i for i,c in enumerate(w) if c=='2']
    for i,j in zip(points,points[1:]):
        s=np.zeros(d,dtype=np.int64);s[i:j]=1;factors.append(s)
    if wide:factors=list(identity)
    us=vstack([csr_matrix(productmat(A,s)) for s in factors],format='csr')
    return us,csr_matrix(es)
def run(w):
    A,E=lift(w)
    r=linprog(np.zeros(A.shape[1]),A_ub=-A,b_ub=np.zeros(A.shape[0]),A_eq=E,b_eq=np.zeros(E.shape[0]),bounds=(1,None),method='highs',options={'time_limit':10})
    return w,r.status
if __name__=='__main__':
    words=base()[::43]
    with ProcessPoolExecutor(3) as pool, (P/'moment.status').open('w',1) as f:
        for w,st in pool.map(run,words):print(w,st,file=f)
