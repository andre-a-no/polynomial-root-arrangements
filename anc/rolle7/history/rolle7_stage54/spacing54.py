"""Finite alternatives implied by monotonicity and interlacing after deletion."""
from base54 import *
from check52 import span
from regional52 import matrices,inherit
from harmonic52 import new_rows
from farkas52 import prove
from spectral53 import data
from itertools import combinations
from scipy.optimize import linprog
from concurrent.futures import ProcessPoolExecutor
import numpy as np
def catalog(w):
    layers=[[i for i,z in enumerate(w) if int(z)==d] for d in range(7)]
    specs=[];always=[]
    for d,x in enumerate(layers):
        n=len(x)
        for t in range(1,n-1):
            y=layers[d+t]
            for k in range(1,n-t):
                m=n-k;c=m-t
                X=np.array([span(x[a],x[a+k]) for a in range(m)])
                Y=np.array([span(y[a],y[a+k]) for a in range(c)])
                always.append(m*Y.sum(axis=0)-c*X.sum(axis=0))
                for h in range(1,c):
                    q,r=divmod(m*h,c)
                    specs.append((X,Y,m,c,h,q,r))
    return np.unique(always,axis=0),specs
def choices(spec,I):
    X,Y,m,c,h,q,r=spec;assert len(set(I))==len(I)==h and min(I)>=0 and max(I)<c
    row=m*Y[list(I)].sum(axis=0)
    return np.unique([row-c*X[list(j)].sum(axis=0)-(r*X[b] if r else 0)
          for j in combinations(range(m),q) for b in (set(range(m))-set(j) if r else [0])],axis=0)
def attempt(A,E,specs,depth):
    sol=linprog(np.ones(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
    if sol.status==2:
        cert=prove(A,E)
        return ['closed',cert] if cert else None
    if not sol.success or depth==0:return
    g=sol.x;best=1.e-7;selected=None
    for s,(X,Y,m,c,h,q,r) in enumerate(specs):
        lhs=Y@g;xx=np.sort(X@g);I=sorted(map(int,np.argsort(lhs)[:h]))
        violation=(c*xx[:q].sum()+r*xx[q]-m*lhs[I].sum())/(m*h)
        if violation>best:best=violation;selected=(s,I)
    if selected:
        s,I=selected;children=[]
        for row in choices(specs[s],I):
            sub=attempt(np.vstack((A,row)),E,specs,depth-1)
            if sub is None:return
            children.append(sub)
        return ['split',s,I,children]
def job(arg):
    w,buf=arg;_,raw,_=json.loads(gzip.decompress(buf));A,E=matrices(w)
    A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0);rows,specs=catalog(w);tree=attempt(np.vstack((A,rows)),E,specs,2)
    if tree:(W/'spacing'/(w+'.json.gz')).write_bytes(gzip.compress(json.dumps([w,tree],separators=(',',':')).encode(),mtime=0))
def run():
    out=W/'spacing';out.mkdir(exist_ok=True);ws=ordered('spacing54')[:int(sys.argv[1])];inherit();ds=data()
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,_ in enumerate(pool.map(job,((w,ds[w]) for w in ws),chunksize=2)):
            if (i+1)%200==0:print(i+1,flush=True)
    (out/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
