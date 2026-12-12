from base52 import *
from regional52 import matrices,inherit
from harmonic52 import D,U,model
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize._highspy import _core as core
import numpy as np,math,csv
from prev_restore44 import signature
def specs(w):
    fixed=[i for i,c in enumerate(w) if c>'1'];ix=[-1,*fixed,28]
    anchors=[-1,*[i for i in fixed if w[i]=='2'],28]
    out=[]
    for i,c in enumerate(w):
        if c>'1':continue
        pairs=set()
        for sequence in [ix,anchors]:
            k=sum(j<i for j in sequence)-1
            for dl,dr in [(0,0),(1,0),(0,1)]:
                a=sequence[max(0,k-dl)];b=sequence[min(len(sequence)-1,k+1+dr)];pairs.add((a,b))
        out.extend((i,a,b) for a,b in sorted(pairs))
    return out
def vectors(w):
    first=next(i for i,c in enumerate(w) if c=='2');last=max(i for i,c in enumerate(w) if c=='2')
    xs=[(np.arange(27)<i).astype(np.int64)*2 for i in range(28)];s=(xs[last]-xs[first])//2
    xs={**dict(enumerate(xs)),-1:xs[first]-s,28:xs[last]+s}
    return [(xs[i]-xs[a],xs[b]-xs[a]) for i,a,b in specs(w)]
def gen(w):
    A,E=matrices(w);M=np.vstack((A,E));h=np.ones(27,dtype=np.int64);opt=model(np.vstack((M,h)),len(A));ix=np.arange(27,dtype=np.int32);mx=int(abs(M).max());data=[]
    for k,(u,v) in enumerate(vectors(w)):
        for j in np.flatnonzero(h!=v):opt.changeCoeff(len(M),int(j),float(v[j]))
        h=v
        for sign in [1,-1]:
            c=sign*u;opt.changeColsCost(27,ix,c.astype(float));opt.run()
            if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            dr=np.asarray(opt.getSolution().row_dual)
            if not np.all(np.isfinite(dr)) or np.max(np.abs(dr))>1.e5:continue
            dr[:len(A)]=np.maximum(dr[:len(A)],0);zz=np.rint(dr*D).astype(np.int64)
            val=min(D if sign==1 else 0,int(zz[-1]));ids=np.flatnonzero(zz[:-1])
            if val<=(0 if sign==1 else -D) or mx*sum(abs(int(zz[j])) for j in ids)+D*8>=2**61:continue
            res=D*c-val*v
            if len(ids):res-=zz[ids]@M[ids]
            err=max(0,-int(res.min()))
            if err*1000>D:continue
            data.append([2*k+int(sign<0),val,err,[[int(j),int(zz[j])] for j in ids]])
    return data
def worker(args):
    j,ws=args
    with gzip.open(P/'bracket'/f'{j:02}.gz','wt',compresslevel=2)as f:
        for w in ws:print(json.dumps([w,gen(w)],separators=(',',':')),file=f)
if __name__=='__main__':
    inherit()
    with (S51/'results/derivative_families.tsv').open()as f:fam={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status51']=='unresolved'}
    ws=sorted(words(),key=lambda w:(not any(signature(z)[0] in fam for z in [w,w[::-1]]),hashlib.sha256(('br'+w).encode()).digest()))[:1300]
    (P/'bracket').mkdir(exist_ok=True)
    with ProcessPoolExecutor(4)as pool:list(pool.map(worker,[(i,ws[i::16]) for i in range(16)]))
    (P/'bracket.done').touch()
