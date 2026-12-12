from base54 import *
from search53 import both_shapes,qbounds,cross_one
from harmonic52 import new_rows,model
from regional52 import matrices,inherit
from spectral53 import data
from scipy.optimize import linprog
from scipy.optimize._highspy import _core as core
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
from cover49 import domains
from verify49 import supported
import subprocess,numpy as np,math
N=65536;D=2**24
def build(tmp,check=False):
    s=(S52/('replay_cross.cpp' if check else 'cross_chart.cpp')).read_text();p=s.index('std::vector<std::array<long long,5>>')
    s=s[:p]+('#include "check_facet54.hpp"\n' if check else '#include "facet54.hpp"\n')+s[p:]
    if check:
        s=s.replace('readShape(argv[9]);','readFaces(argv[9]);readShape(argv[9]);')
        k='if(shapeReject(tail,low,high))return;';s=s.replace(k,k+'if(!clipFaces(low,high))return;')
    else:
        s=s.replace('readShape(argv[10]);','readFaces(argv[10]);readShape(argv[10]);')
        k='if(shapeReject(tail,l,u))return;';s=s.replace(k,k+'if(!clipFaces(l,u))return;')
        s=s.replace('nodes>=3000','nodes>=6200')
        k='        int axis=1;for(int j=2;';assert k in s
        s=s.replace(k,'''        if(level>deepest54){deepest54=level;for(int i=0;i<21;i++){seed54[2*i]=l[i];seed54[2*i+1]=u[i];}}
'''+k)
        k='out.flush();std::cerr<<f.tail';s=s.replace(k,'if(closed==0&&deepest54>=0){std::ofstream seed(seedPath54);for(auto n:seed54)seed<<n<<" ";}\n        '+k)
    f=tmp/('facetcheck.cpp' if check else 'facetsearch.cpp');f.write_text(s);exe=f.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17','-I',P,f,'-o',exe],check=True);return exe
def basis(w,flip):
    q=[i for i,c in enumerate(w) if c=='1'];markers=[i for i,c in enumerate(w) if c!='0'];k=np.arange(27)
    rows=[(k<i).astype(np.int64) for i in range(28)]
    U=np.array([rows[q[-1]]-rows[i] for i in reversed(markers)] if flip else [rows[i]-rows[q[0]] for i in markers]);return U,rows[q[-1]]-rows[q[0]]
def weights(A,E,U,h,lower,upper):
    L=len(A);n=len(U)
    ub=np.pad(np.vstack((-A,U,-U)),((0,0),(0,1)));ub[L:,-1]=-1
    eq=np.pad(np.vstack((E,h)),((0,0),(0,1)))
    r=linprog(np.r_[np.zeros(27),1],A_ub=ub,b_ub=np.r_[np.zeros(L),upper,-lower],A_eq=eq,b_eq=np.r_[np.zeros(len(E)),1],bounds=(0,None),method='highs')
    if not r.success or r.fun<2e-7:return []
    y=r.ineqlin.marginals;d=y[L+n:]-y[L:L+n];d=d/max(abs(d));out=[]
    for scale in [32,128,512]:
        v=np.rint(d*scale).astype(np.int64);v//=np.gcd.reduce(abs(v));out.append(v)
    return out
def support(A,E,U,h,d):
    M=np.vstack((A,E,h));obj=d@U;opt=model(M,len(A));opt.changeColsCost(27,np.arange(27,dtype=np.int32),obj.astype(float));opt.run()
    if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:return None
    y=np.asarray(opt.getSolution().row_dual)
    if not np.all(np.isfinite(y)) or np.max(abs(y))>1.e7:return None
    y[:len(A)]=np.maximum(y[:len(A)],0);zz=np.rint(y*D).astype(np.int64);ids=np.flatnonzero(zz)
    if int(abs(M).max())*sum(abs(int(zz[i])) for i in ids)+D*sum(map(abs,map(int,d)))>=2**61:return None
    residual=D*obj-zz[ids]@M[ids];b=int(zz[-1]);val=N*(b+2*min(0,int(residual.min())))//D
    return [d.tolist(),val,b,[[int(i),int(zz[i])] for i in ids if i<len(M)-1]]
def face_text(proofs):
    out=[]
    for d,b,*_ in proofs:
        terms=[(i,x) for i,x in enumerate(d) if x];out.append(' '.join(map(str,[len(terms),b,*(n for p in terms for n in p)])))
    return ''.join(s+'\n' for s in out)
def job(args):
    w,buf,sb,qb,rev=args;A,E=matrices(w);_,raw,_=json.loads(gzip.decompress(buf));A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0)
    t,m,*_=domains(w,*inherit(),False,rev);flip=(t,m)!=signature(w);U,h=basis(w,flip)
    out=W/'adaptive';proofs=[];seen=set();starts=[];ok=False
    with TemporaryDirectory(dir=out)as d:
        sub=Path(d);lin=sub/(w+'.lin');seed=Path(str(lin)+'.seed')
        for turn in range(7):
            Path(str(lin)+'.faces').write_text(face_text(proofs));seed.unlink(missing_ok=True)
            if cross_one(w,rev,sb,qb,sub,W/'facetsearch',63,1800):ok=True;break
            if not seed.exists():break
            coords=np.array(list(map(int,seed.read_text().split()))).reshape(21,2)/N
            lo,hi=coords.T;ctr=(lo+hi)/2
            qids=[i for i,c in enumerate(t) if c=='0'];qr=ctr[qids]
            if flip:qr=1-qr[::-1]
            starts.append(qr.tolist())
            count=len(proofs)
            for l,u in [(lo,hi),(ctr,ctr)]:
                for v in weights(A,E,U,h,l,u):
                    z=tuple(v)
                    if z in seen:continue
                    seen.add(z);rec=support(A,E,U,h,v)
                    if rec and rec[1]>np.dot(v,ctr)*N+0.001:proofs.append(rec)
                if len(proofs)>count:break
            if len(proofs)==count:break
    if ok:(out/(w+'.json')).write_text(json.dumps({'word':w,'reverse':rev,'planes':proofs},separators=(',',':')))
    return w,starts,len(proofs)
def run():
    build(W);inherit();ds=data();sb=both_shapes();qb=qbounds();ws=ordered('adaptive54')[:int(sys.argv[1])];d=W/'adaptive';d.mkdir(exist_ok=True)
    total=0
    with ProcessPoolExecutor(int(sys.argv[2]))as pool,gzip.open(d/'seeds.gz','wt')as f:
        for i,(w,ss,n) in enumerate(pool.map(job,((w,ds[w],sb[w],qb[w],int(w[-7:],7)%2==0) for w in ws),chunksize=1)):
            total+=n;print(json.dumps([w,ss]),file=f)
            if (i+1)%100==0:print(i+1,total,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
