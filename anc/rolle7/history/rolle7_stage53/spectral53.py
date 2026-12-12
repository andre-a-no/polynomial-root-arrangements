"""Generate separating necessary inequalities for consecutive blocks of critical points."""
from base53 import *
import numpy as np
from scipy.optimize import linprog
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from regional52 import matrices,inherit
from harmonic52 import new_rows
from farkas52 import prove
W=P.parent/'work53'
DEN=4096
@lru_cache(maxsize=None)
def basis(n,j):
    # The last n-j-1 coordinates coincide and the whole vector has mean zero.
    B=np.zeros((n,j+1))
    for h in range(j):B[h,h]=1;B[j,h]=-1
    B[j,j]=-(n-j-1);B[j+1:,j]=1
    return np.linalg.qr(B)[0]
def propose(w,g):
    vals=np.r_[0,np.cumsum(g)];vals=vals/vals[-1];out=[]
    for d in range(5):
        orig=np.flatnonzero([int(c)==d for c in w]);next_=np.flatnonzero([int(c)==d+1 for c in w]);n=len(orig)
        for flip in (False,True):
            x,y=(orig[::-1],next_[::-1]) if flip else (orig,next_)
            sg=-1 if flip else 1;xx=sg*vals[x];yy=sg*vals[y]
            for j in range(1,n-1):
                Q=basis(n,j);collapsed=np.minimum(xx,xx[j+1]);v,V=np.linalg.eigh(Q.T@(collapsed[:,None]*Q))
                loss=np.cumsum((v-yy[:j+1])[::-1])
                for k0 in np.flatnonzero(loss>0.000002):
                    k=int(k0)+1
                    Z=np.rint((Q@V[:,-k:])*256).astype(np.int64)
                    Z[j,:]-=Z.sum(axis=0)
                    assert np.all(Z[j+1:]==Z[j+1]) and not Z.sum(axis=0).any()
                    gram=Z.T@Z
                    try:diag=(Z*np.linalg.solve(gram,Z.T).T).sum(axis=1)
                    except np.linalg.LinAlgError:continue
                    weights=np.floor(DEN*np.cumsum(diag[::-1])[::-1][1:j+2]-1e-8).astype(np.int64)
                    # x and y are already in the reflected order. Offsets cancel.
                    c=np.zeros(28,dtype=np.int64);c[y[j-k+1:j+1]]+=DEN;c[x[0]]-=DEN*k
                    for a,b,h in zip(x,x[1:],weights):c[a]+=h;c[b]-=h
                    row=-sg*c.cumsum()[:27];assert not c.sum()
                    if np.dot(row,g)>=-1e-7*sum(g):continue
                    div=int(np.gcd.reduce(abs(row)));out.append((row//div,[d,int(flip),j,k,Z.tolist(),weights.tolist()]))
    return out
def solve(args):
    w,compressed,iters=args
    harm=json.loads(gzip.decompress(compressed))[1] if compressed else []
    A,E=matrices(w)
    if harm:A=np.unique(np.vstack((A,new_rows(w,harm))),axis=0)
    cuts=[];seen=set()
    for _ in range(iters+1):
        res=linprog(np.ones(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
        if res.status==2:
            proof=prove(A,E)
            if proof:return w,cuts,proof
            break
        if res.status or _==iters:break
        new=[]
        for row,rec in propose(w,res.x):
            b=tuple(row)
            if b not in seen:seen.add(b);new.append(row);cuts.append(rec)
        if not new:break
        A=np.vstack([A,*new])
    return w,[],None
def data():
    ds={}
    for f in (S52/'harm').glob('*.gz'):
        with gzip.open(f,'rb')as h:
            for line in h:ds[line[2:30].decode()]=gzip.compress(line,compresslevel=1,mtime=0)
    return ds
def run():
    mode=sys.argv[1];ws=ordered()[:int(sys.argv[2])];d=W/mode;d.mkdir(exist_ok=True)
    inherit();ds=data()
    with ProcessPoolExecutor(int(sys.argv[3]))as pool:
        for i,(w,cs,proof) in enumerate(pool.map(solve,((w,ds[w],int(sys.argv[4])) for w in ws),chunksize=2)):
            if proof:(d/(w+'.json')).write_text(json.dumps([w,cs,proof],separators=(',',':')))
            if i%100==99:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
