from base52 import *
from regional52 import matrices,inherit
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import linprog
from fractions import Fraction
from math import lcm,gcd
from functools import reduce
from scipy.sparse import csr_matrix
import numpy as np,sympy as sp,time
def prove(A,E):
    M=np.vstack((A,E));m=len(M)
    # First detect feasibility of all strict gaps; normalization is by scaling g.
    primal=linprog(np.zeros(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
    if primal.status!=2:return
    B=np.zeros((28,m+27),dtype=np.int64);B[:27,:m]=M.T;B[:27,m:]=np.eye(27,dtype=np.int64);B[-1,m:]=1
    rhs=[0]*27+[1]
    result=linprog(np.zeros(m+27),A_eq=csr_matrix(B),b_eq=rhs,bounds=[(0,None)]*len(A)+[(None,None)]*len(E)+[(0,None)]*27,method='highs')
    if result.status:return
    ids=np.flatnonzero(abs(result.x)>1.e-12)
    def good(v):
        arr=sum((M[j].astype(object)*int(k) for j,k in zip(ids,v) if j<m),np.zeros(27,dtype=object))
        return all(k>=0 or len(A)<=j<m for j,k in zip(ids,v)) and max(arr)<=0 and min(arr)<0
    def encode(v):
        g=reduce(gcd,(abs(int(k)) for j,k in zip(ids,v) if j<m),0)
        return [[int(j),int(k)//g] for j,k in zip(ids,v) if j<m and k]
    for cap in [1000,1000000,1000000000]:
        rs=[Fraction(float(result.x[j])).limit_denominator(cap) for j in ids];den=lcm(*(q.denominator for q in rs))
        v=[int(q*den) for q in rs]
        if good(v):return encode(v)
    try:
        pol,params=sp.Matrix(B[:,ids].tolist()).gauss_jordan_solve(sp.Matrix(rhs))
        if params.rows:return
        den=lcm(*(int(x.q) for x in pol));v=[int(x*den) for x in pol]
        if good(v):return encode(v)
    except ValueError:pass
def shard(item):
    phase,j,rows=item
    from harmonic52 import new_rows
    with gzip.open(P/('farkas_'+phase)/f'{j:02}.gz','wt')as out:
        for record in rows:
            w=record if phase=='regional' else record[0];A,E=matrices(w)
            if phase!='regional':A=np.unique(np.vstack((A,new_rows(w,record[1]))),axis=0)
            p=prove(A,E)
            if p:print(json.dumps([w,p],separators=(',',':')),file=out)
def harm_file(j):
    from batches52 import closed
    f=P/'harm'/f'{j:02}.gz'
    while not closed(f):time.sleep(2)
    shard(('harm',j,[json.loads(s) for s in lines(f)]))
if __name__=='__main__':
    phase=sys.argv[1];ws=words();inherit();out=P/('farkas_'+phase);out.mkdir(exist_ok=True)
    with ProcessPoolExecutor(4)as pool:
        if phase=='regional':list(pool.map(shard,[(phase,i,ws[i::20]) for i in range(20)]))
        else:list(pool.map(harm_file,range(32)))
    (P/('farkas_'+phase+'.done')).touch()
    print(phase,sum(len(lines(f)) for f in out.glob('*.gz')),flush=True)
