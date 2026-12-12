"""Outer cone on all 378 pairwise products of the 27 positive gaps."""
from base55 import *
from check52 import span
from harmonic52 import new_rows
from regional52 import matrices,inherit
from spectral53 import data
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement
import math,numpy as np
pairs=list(combinations_with_replacement(range(27),2));u,v=np.array(pairs).T
ix=np.zeros((27,27),np.int64)
ix[u,v]=ix[v,u]=np.arange(len(u))
def mul(a,b):
    return a[u]*b[v]+(u!=v)*a[v]*b[u]
def model(w,A,E):
    y=np.array([span(0,i) for i in range(28)]);y-=y[w.index('6')].copy()
    radius=y[w.rindex('5')];r2=mul(radius,radius)
    eq=[]
    for row in E:
        for i in range(27):
            z=np.zeros(len(u),np.int64);z[ix[i]]=row;eq.append(z)
    for d in range(5):
        orig=y[[j for j,k in enumerate(w) if k==str(d)]];n=len(orig)
        eq.append(sum(mul(z,z) for z in orig)-n*(n-1)*r2)
    return np.array(eq)
def lifted(A,rows):
    M=np.zeros((len(rows),len(u)),np.int64)
    for i,(a,b) in enumerate(rows):
        if b<27:M[i,ix[b]]=A[a]
        else:M[i]=mul(A[a],A[b-27])
    return M
def run_one(pair):
    w,buf,cap=pair;A,E=matrices(w);_,raw,_=json.loads(gzip.decompress(buf));A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0)
    eq=model(w,A,E);base=csr_matrix(eq);selected=[];seen=set()
    # Use a few hundred violated RLT inequalities instead of the full order-cone square.
    size=np.abs(A).sum(axis=1);Afloat=A/size[:,None]
    for k in range(cap):
        M=lifted(A,selected)
        r=linprog(np.ones(len(u)),A_ub=-csr_matrix(M),b_ub=np.zeros(len(M)),A_eq=base,b_eq=np.zeros(len(eq)),bounds=(1,None),method='highs',
                  options={'time_limit':4,'presolve':True})
        if r.status==2:
            return w,selected
        if not r.success:break
        X=r.x[ix];V=Afloat@X/np.maximum(np.max(X,axis=0),1)[None,:]
        candidates=[]
        for j in range(27):
            for a in np.argsort(V[:,j])[:2]:
                if V[a,j]<-1e-8:candidates.append((int(a),j))
        if k>=2:
            # Search products of proper faces, as well as products with single gaps.
            keys=np.unique(np.argsort(V,axis=0)[:6].ravel())
            add=np.linspace(0,len(A)-1,min(100,len(A)),dtype=int);keys=np.unique(np.r_[keys,add])
            Q=Afloat[keys]@X@Afloat[keys].T
            for z in np.argsort(Q.ravel())[:32]:
                a,b=np.unravel_index(z,Q.shape)
                if Q[a,b]<-1e-7:
                    m,n=sorted((int(keys[a]),int(keys[b])));candidates.append((m,n+27))
        fresh=sorted(set(candidates)-seen);seen.update(fresh);selected+=fresh
        if not fresh:break
    return w,None
def run():
    d=W/'lift';d.mkdir(exist_ok=True);ws=ordered('lift')[:int(sys.argv[1])];ds=data();inherit()
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,(w,rows) in enumerate(pool.map(run_one,((w,ds[w],int(sys.argv[3])) for w in ws),chunksize=1)):
            if rows:(d/(w+'.nominated')).write_text(json.dumps(rows))
            if i%10==9:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
