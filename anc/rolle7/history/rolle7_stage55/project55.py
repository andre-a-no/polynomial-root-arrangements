"""Certified supporting planes for low-dimensional images of the full order cone."""
from base55 import *
from mixed55 import layout,spec
from spectral53 import data
from regional52 import matrices,inherit
from harmonic52 import new_rows,model
from scipy.optimize._highspy import _core as core
from scipy.spatial import ConvexHull,QhullError
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import numpy as np,math
K=65536;D=2**24
def positions(w,mode):
    if mode.startswith('cone'):
        base=int(mode[-1]);return base,[j for j,c in enumerate(w) if int(c)==base]
    base,ranks=spec(mode);return base,layout(w,base,ranks)[1][:-1]
def matrix(indices):
    ix=np.arange(27);return np.array([(ix>=a)&(ix<b) for a,b in zip(indices,indices[1:])],dtype=np.int64)
def necessary(base):
    # Successive compressions give spread(P)/spread(layer n) <= 6/(n-1).
    n=7-base;return (6+n-2)//(n-1)
def solve(w,mode,A,E):
    base,idx=positions(w,mode);Z=matrix(idx);N=len(Z);h=Z.sum(axis=0);M=np.vstack((A,E));lim=necessary(base);mx=int(abs(M).max())
    opt=model(np.vstack((M,h)),len(A));ix=np.arange(27,dtype=np.int32);seen=set();points=[];proofs=[]
    def add(d):
        d=np.asarray(d,dtype=np.int64);d-=min(d);g=math.gcd(*map(int,d))
        if not g:return
        d//=g;t=tuple(d)
        if t in seen:return
        seen.add(t);obj=d@Z;opt.changeColsCost(27,ix,obj.astype(float));opt.run()
        if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:return
        sol=opt.getSolution();points.append(Z@np.asarray(sol.col_value))
        y=np.array(sol.row_dual);y[:len(A)]=np.maximum(y[:len(A)],0)
        if not np.all(np.isfinite(y)) or np.max(abs(y))>1.e9:return
        ww=np.rint(D*y).astype(np.int64);ids=np.flatnonzero(ww[:-1]);off=int(ww[-1])
        if mx*sum(abs(int(ww[j])) for j in ids)+abs(off)+int(max(d))*D>=2**61:return
        rz=D*obj-off*h
        if len(ids):rz-=ww[ids]@M[ids]
        value=K*(off+lim*min(0,int(rz.min())))//D
        if value>0:proofs.append([list(map(int,d)),value,off,[[int(j),int(ww[j])] for j in ids]])
    for i in range(N):
        for j in range(N):
            if i==j:continue
            d=np.zeros(N,dtype=np.int64);d[i]=1;d[j]=-1;add(d)
        for sg in (-1,1):
            d=np.zeros(N,dtype=np.int64);d[i]=sg;add(d)
    for it in range(2):
        pts=np.unique(np.round(np.array(points)[:,:-1],10),axis=0)
        try:hull=ConvexHull(pts)
        except QhullError:break
        ds=[]
        for e in hull.equations:
            a=np.r_[-e[:-1],0];a/=max(abs(a))
            dd=np.rint(a*(24 if it==0 else 128)).astype(int);ds.append(tuple(dd-min(dd)))
        for d in sorted(set(ds))[:40 if N<=4 else 32]:add(d)
    return proofs
def extra_rows(proofs):
    return [tuple(K*int(k)-v for k in d) for d,v,off,m in proofs]
def check(w,mode,A,E,proofs):
    base,idx=positions(w,mode);Z=matrix(idx).astype(object);h=Z.sum(axis=0);M=np.vstack((A,E)).astype(object);lim=necessary(base)
    for d,val,b,ds in proofs:
        assert len(d)==len(Z) and len({j for j,c in ds})==len(ds);v=D*(np.array(d,dtype=object)@Z)-b*h
        for j,c in ds:
            assert 0<=j<len(M) and (j>=len(A) or c>=0);v-=c*M[j]
        assert val<=K*(b+lim*min(0,min(v)))//D
    return extra_rows(proofs)
def job(args):
    w,buf,modes=args;_,raw,_=json.loads(gzip.decompress(buf));A,E=matrices(w);A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0)
    for mode in modes:
        d=W/('hull'+mode);p=solve(w,mode,A,E);(d/(w+'.json.gz')).write_bytes(gzip.compress(json.dumps(p,separators=(',',':')).encode(),compresslevel=2,mtime=0))
def run():
    modes=sys.argv[1].split(',');ws=ordered('hull')[:int(sys.argv[2])];ds=data();inherit()
    for m in modes:(W/('hull'+m)).mkdir(exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[3]))as pool:
        for i,_ in enumerate(pool.map(job,((w,ds[w],modes) for w in ws),chunksize=2)):
            if (i+1)%100==0:print(i+1,flush=True)
    for m in modes:(W/('hull'+m)/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
