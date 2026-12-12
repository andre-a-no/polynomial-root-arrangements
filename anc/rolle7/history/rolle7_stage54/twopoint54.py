"""Prefix truncation, root monotonicity and exact two-point reference polynomials."""
from base54 import *
from check52 import span
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from regional52 import matrices,inherit
from harmonic52 import new_rows
from farkas52 import prove
from spectral53 import data
import numpy as np,sympy as sp,math
N=4096
@lru_cache(maxsize=1)
def rules():
    z=sp.symbols('z');out=[]
    for n in range(3,8):
        for m in range(2,n+1):
            for a in range(m-1):
                p=sp.Poly(z**(a+1)*(z-1)**(m-a-1),z)
                for t in range(1,m):
                    p=p.diff();roots=p.intervals(eps=sp.Rational(1,2**40));ivals=[iv for iv,k in roots for _ in range(k)]
                    for j,((l,u)) in enumerate(ivals):
                        v=int(sp.ceiling(N*u))
                        if l>0 and u<1:out.append((n,m,a,t,j,v))
    return out
def bounds(w):
    levels=[[i for i,c in enumerate(w) if int(c)==j] for j in range(7)]
    ps=np.array([[int(k<i) for k in range(27)] for i in range(28)],dtype=np.int64)
    rows=[]
    for rev in (0,1):
        ids=[a[::-1] if rev else a for a in levels];sg=-1 if rev else 1
        table=[(ids[7-n][a],ids[7-n][m-1],ids[7-n+t][j],v) for n,m,a,t,j,v in rules()]
        a,b,j,v=np.array(table).T
        rows.extend(sg*((N-v[:,None])*ps[a]+v[:,None]*ps[b]-N*ps[j]))
    return np.unique([r//np.gcd.reduce(abs(r)) for r in rows if np.min(r)<0],axis=0)
def job(pair):
    w,buf=pair;_,raw,_=json.loads(gzip.decompress(buf));A,E=matrices(w)
    A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0);A=np.vstack((A,bounds(w)))
    proof=prove(A,E)
    if proof:(W/'twopoint'/(w+'.json.gz')).write_bytes(gzip.compress(json.dumps([w,proof],separators=(',',':')).encode()))
def run():
    d=W/'twopoint';d.mkdir(exist_ok=True);rules();inherit();ds=data();ws=ordered('two54')[:int(sys.argv[1])]
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,_ in enumerate(pool.map(job,((w,ds[w]) for w in ws),chunksize=4)):
            if (i+1)%500==0:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
