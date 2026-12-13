"""Certified relative positions of all 28 physical roots, followed by exact interval subdivision."""
from base57 import *
from strong57 import matrix
from harmonic52 import model
from scipy.optimize._highspy import _core as core
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from functools import lru_cache
from tempfile import TemporaryDirectory
import numpy as np,subprocess
Q=65536
D=2**34
def lin(w):
    A,E=matrix(w);M=np.vstack((A,E));return A,E,M
def bounds(w):
    A,E,M=lin(w);h=np.ones(27,dtype=np.int64);ix=np.arange(27,dtype=np.int32);opt=model(np.vstack((M,h)),len(A))
    mx=np.abs(M).max(1);cuts=[]
    for a,b in combinations(range(28),2):
        v=((ix>=a)&(ix<b)).astype(np.int64)
        for sg in (-1,1):
            c=v*sg;opt.changeColsCost(27,ix,c.astype(float));opt.run()
            if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            y=np.asarray(opt.getSolution().row_dual[:-1]);y[:len(A)]=np.maximum(y[:len(A)],0)
            if not np.all(np.isfinite(y)) or np.max(abs(y))>1.e7:continue
            ww=np.rint(y*D).astype(np.int64);ids=np.flatnonzero(ww)
            if sum(int(mx[j])*abs(int(ww[j])) for j in ids)+D>=2**61:continue
            res=D*c
            if len(ids):res=res-ww[ids]@M[ids]
            V=int(res.min())*Q//D
            if V>(0 if sg==1 else -Q):cuts.append([a,b,sg,V,[[int(j),int(ww[j])] for j in ids]])
    return cuts
def domain(w,proof,verify=False):
    A,E,M=lin(w);B=np.zeros((28,28),np.int64);B[np.triu_indices(28,1)]=Q;B[27,0]=-Q;seen=set()
    for a,b,sg,v,z in proof:
        assert 0<=a<b<28 and sg in (-1,1) and (a,b,sg) not in seen;seen.add((a,b,sg))
        if verify:
            rem=[D*sg*int(a<=i<b) for i in range(27)]
            for j,k in z:
                assert 0<=j<len(M) and type(k)==int and (j>=len(A) or k>=0)
                for i,t in enumerate(M[j]):rem[i]-=k*int(t)
            assert v<=min(rem)*Q//D
        if sg==1:B[b,a]=min(B[b,a],-v)
        else:B[a,b]=min(B[a,b],-v)
    return B
def flows(w):
    A,E,M=lin(w);ans=[]
    for a in np.vstack((M,-E)):
        c=np.r_[-a[0],a[:-1]-a[1:],a[-1]]
        # Select sparse inexpensive inequalities; each retained row is exact.
        if np.count_nonzero(c)>9 or int(abs(c).sum())>2**30:continue
        pos=[(int(i),int(c[i])) for i in np.flatnonzero(c>0)];neg0=[(int(i),int(-c[i])) for i in np.flatnonzero(c<0)]
        if not pos:continue
        for neg in [neg0,neg0[::-1]]:
            a0=pos.copy();b0=neg.copy();r=[]
            while a0:
                x,v=a0.pop();y,k=b0.pop();m=min(v,k);r.append((y,x,m))
                if v>m:a0.append((x,v-m))
                if k>m:b0.append((y,k-m))
            assert not b0
            ans.append(tuple(r))
    return list(dict.fromkeys(ans))
def render(w,B):
    fs=flows(w);return w+'\n'+'\n'.join(' '.join(map(str,row)) for row in B)+'\n'+str(len(fs))+'\n'+''.join(str(len(r))+' '+ ' '.join(str(v) for t in r for v in t)+'\n' for r in fs)
def run(w,cap,d):
    cuts=bounds(w)
    with TemporaryDirectory(dir=d)as sub:
        p=Path(sub);inp=p/'input';out=p/'tree';inp.write_text(render(w,domain(w,cuts)));subprocess.run([WORK/'distance',inp,str(cap),out],check=True)
        if out.exists():return [cuts,out.read_text()]
def binary():
    folder=TemporaryDirectory();p=Path(folder.name)/'check';subprocess.run(['g++','-O2','-std=c++17',ROOT/'distance57.cpp','-o',p],check=True);return folder,p
@lru_cache(maxsize=1)
def verifier():return binary()
def verify(w,p):
    cuts,raw=p;B=domain(w,cuts,True);f,exe=verifier()
    with TemporaryDirectory()as sub:
        t=Path(sub);i=t/'in';o=t/'tree';i.write_text(render(w,B));o.write_text(raw);k=int(subprocess.check_output([exe,i,'check',o]));assert k==len(raw.splitlines());return k
def job(arg):
    ws,j,cap,d=arg
    with (d/f'{j}.hits').open('w')as f:
        for w in ws:
            pr=run(w,cap,d)
            if pr:print(json.dumps([w,'i',pr],separators=(',',':')),file=f,flush=True)
def main():
    name,N,cap,workers=sys.argv[1:];ws=sorted(pending(),key=lambda w:hashlib.sha256(('interval57'+w).encode()).digest())[:int(N)]
    from strong57 import inputs
    from regional52 import inherit
    inputs();inherit();d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(ws[i:i+4],i,int(cap),d) for i in range(0,len(ws),4)]
    with ProcessPoolExecutor(int(workers))as pool:
        for j,_ in enumerate(pool.map(job,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'node_limit':int(cap),'grid':Q}))
if __name__=='__main__':main()
