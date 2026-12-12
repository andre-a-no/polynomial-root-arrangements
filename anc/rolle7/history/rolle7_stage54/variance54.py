"""Linear outer approximations to exact equalities of adjacent root variances."""
from base54 import *
from check52 import span,dual_rows
from harmonic52 import model,new_rows
from regional52 import matrices,inherit
from spectral53 import data
from farkas52 import prove
from scipy.optimize import linprog
from scipy.optimize._highspy import _core as core
from concurrent.futures import ProcessPoolExecutor
import numpy as np,math
N=256;D=2**24
def specs(w):
    mid=w.index('6');rows=[];terms=[];lookup={}
    for j in range(5):
        x=[i for i,c in enumerate(w) if int(c)==j];y=[i for i,c in enumerate(w) if int(c)==j+1];n=len(x);S=(x[0],x[-1])
        def record(a,b):
            u,v=sorted((a,b));z=(u,v,*S)
            if z not in lookup:lookup[z]=len(terms);terms.append(z)
            return lookup[z]
        for origin in sorted(set([mid,x[0],x[-1],*y])):
            weights={}
            for inds,k in [(x,n-2),(y,-n),([mid],n)]:
                for i in inds:
                    if i!=origin:
                        idx=record(i,origin);weights[idx]=weights.get(idx,0)+k
            rows.append((S,sorted((idx,c) for idx,c in weights.items() if c)))
        weights={}
        for inds,mul in [(x,(n-1)*(n-2)),(y,-n*n)]:
            for a in range(len(inds)):
                for b in inds[:a]:weights[record(inds[a],b)]=mul
        rows.append((S,sorted(weights.items())))
    return terms,rows
def project(w,A,E,terms):
    M=np.vstack((A,E));ix=np.arange(27,dtype=np.int32);mx=int(abs(M).max());h=np.ones(27,dtype=np.int64)
    opt=model(np.vstack((M,h)),len(A));proof=[];bound={}
    for i,(l,r,a,b) in enumerate(terms):
        u=span(l,r);v=span(a,b)
        for k in np.flatnonzero(h!=v):opt.changeCoeff(len(M),int(k),float(v[k]))
        h=v;lr=[]
        for sign in [1,-1]:
            c=sign*u;opt.changeColsCost(27,ix,c.astype(float));opt.run();default=0 if sign==1 else -N;val=default
            if opt.getModelStatus()==core.HighsModelStatus.kOptimal:
                dr=np.asarray(opt.getSolution().row_dual)
                if np.all(np.isfinite(dr)) and np.max(np.abs(dr))<1e5:
                    dr[:len(A)]=np.maximum(dr[:len(A)],0);zz=np.rint(dr*D).astype(np.int64)
                    bnd=min(D if sign==1 else 0,int(zz[-1]));ids=np.flatnonzero(zz[:-1])
                    if bnd>(0 if sign==1 else -D) and mx*sum(abs(int(zz[k])) for k in ids)+8*D<2**61:
                        res=D*c-bnd*v
                        if len(ids):res-=zz[ids]@M[ids]
                        e=max(0,-int(res.min()));val=max(default,(N*(bnd-3*e))//D)
                        if val>default:proof.append([2*i+int(sign<0),bnd,e,[[int(k),int(zz[k])] for k in ids]])
            lr.append(val)
        bound[i]=(lr[0],-lr[1]);assert lr[0]<=-lr[1]
    return proof,bound
def rows_at(terms,forms,bounds,g):
    extra=[];meta=[]
    for j,(S,items) in enumerate(forms):
        h=span(*S);val=h@g
        for sign in [1,-1]:
            row=np.zeros(27,dtype=np.int64);ts=[]
            for idx,c in items:
                u=span(*terms[idx][:2]);k=c*sign;l,r=bounds[idx]
                if k>0:row+=k*(N*(l+r)*u-l*r*h)
                else:
                    t=max(l,min(r,round(float(N*(u@g)/val))));ts.append(t)
                    row+=k*(2*N*t*u-t*t*h)
            if np.dot(g,row)>=-1e-7*val:continue
            extra.append(row//np.gcd.reduce(abs(row)));meta.append([j,sign,ts])
    return extra,meta
def job(args):
    w,buf=args;_,raw,_=json.loads(gzip.decompress(buf));A,E=matrices(w)
    A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0);terms,forms=specs(w);history=[]
    for iteration in range(3):
        p,b=project(w,A,E,terms);records=[];initial=A
        for step in range(6):
            rr=linprog(np.ones(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
            if rr.status==2:
                proof=prove(A,E)
                if proof:return w,[*history,[p,records]],proof
                return w,None,None
            if not rr.success:return w,None,None
            extra,ms=rows_at(terms,forms,b,rr.x)
            if not extra:break
            records.extend(ms);A=np.vstack((A,*extra))
        history.append([p,records])
        if len(A)==len(initial):break
    return w,None,None
def run():
    start=int(sys.argv[3]) if len(sys.argv)>3 else 0;ws=ordered('variance54')[start:int(sys.argv[1])];d=W/'variance';d.mkdir(exist_ok=True);inherit();ds=data()
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,(w,history,proof) in enumerate(pool.map(job,((w,ds[w]) for w in ws),chunksize=1)):
            if proof:(d/(w+'.json.gz')).write_bytes(gzip.compress(json.dumps([w,history,proof],separators=(',',':')).encode()))
            if i%50==49:print(i+1,flush=True)
    (d/(f'completed_{start}_{start+len(ws)}.txt' if start else 'targets.txt')).write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
