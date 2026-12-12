"""One-extremum integrals with individually bounded outside roots."""
from base52 import *
from regional52 import matrices as initial,inherit
from harmonic52 import D,U,gap,model
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from functools import lru_cache
import numpy as np,math,lp49
from shape_bounds50 import vectors,obj
from scipy.optimize._highspy import _core as core
from fractions import Fraction as F
def windows(w):
    wins=[]
    for d in range(5):
        roots=[i for i,c in enumerate(w) if int(c)==d]
        crit=[i for i,c in enumerate(w) if int(c)==d+1]
        sign=[0 if i in roots else 1-2*(sum(x>i for x in roots)%2) for i in range(28)]
        for a,b in combinations(range(28),2):
            s=sign[b]-sign[a]
            if not s and (sign[a] or sign[b]):continue
            mid=[j for j in crit if a<j<b]
            if len(mid)!=1:continue
            # Retain exact equalities between consecutive real roots and intervals
            # whose other endpoint is a critical or higher derivative marker.
            if a not in roots and b not in roots:continue
            ls=[k for k in crit if k<=a];rs=[k for k in crit if k>=b]
            if len(rs)%2:s=-s
            wins.append((a,b,mid[0],s,tuple(ls),tuple(rs)))
    return wins
def termlists(wins):
    def ratios(a,b,ls,rs):
        return [(k,a,k,b) if k<a else None for k in ls]+[(b,k,a,k) if k>b else None for k in rs]
    terms=[ratios(a,b,l,r) for a,b,y,s,l,r in wins]
    order=sorted({z for ts in terms for z in ts if z},key=lambda z:(z[2:],z[:2]))
    return terms,order
def get_ratios(A,E,order):
    M=np.vstack((A,E));h=np.ones(27,dtype=np.int64);opt=model(np.vstack((M,h)),len(A));ix=np.arange(27,dtype=np.int32);mx=int(abs(M).max());data=[]
    for i,(a,b,c,d) in enumerate(order):
        u=gap(a,b);v=gap(c,d)
        for k in np.flatnonzero(h!=v):opt.changeCoeff(len(M),int(k),float(v[k]))
        h=v
        for sign in [1,-1]:
            cost=sign*u;opt.changeColsCost(27,ix,cost.astype(float));opt.run()
            if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            dr=np.asarray(opt.getSolution().row_dual)
            if not np.all(np.isfinite(dr)) or np.max(np.abs(dr))>1.e5:continue
            dr[:len(A)]=np.maximum(dr[:len(A)],0);zz=np.rint(dr*D).astype(np.int64)
            val=min(D if sign==1 else 0,int(zz[-1]));ids=np.flatnonzero(zz[:-1])
            if val<=(0 if sign==1 else -D) or mx*sum(abs(int(zz[j])) for j in ids)+D*4>=2**61:continue
            residual=D*cost-val*v
            if len(ids):residual-=zz[ids]@M[ids]
            err=max(0,-int(residual.min()))
            if err*1000>D:continue
            data.append([2*i+int(sign<0),val,err,[[int(j),int(zz[j])] for j in ids]])
    return data
@lru_cache(maxsize=40000)
def mean(L,R,dir):
    # All coordinates on a grid of 64. Use unnormalized Bernstein coefficients.
    co=[1]
    for v,z in [*((x,64) for x in L),*((64,x) for x in R)]:
        tt=[0]*(len(co)+1)
        for j,c in enumerate(co):tt[j]+=c*v;tt[j+1]+=c*z
        co=tt
    n=len(co)-1;weights=[x*math.factorial(j)*math.factorial(n-j) for j,x in enumerate(co)]
    num=U*sum((j+1)*v for j,v in enumerate(weights));den=(n+2)*sum(weights)
    return (num+den-1)//den if dir==1 else num//den
def make_rows(w,proof):
    wins=windows(w);ts,order=termlists(wins);dct={(order[k//2],k%2):(b,e) for k,b,e,ls in proof};out=[]
    for (a,b,y,s,L,R),zz in zip(wins,ts):
        for upper in ((1,) if s>0 else (0,) if s<0 else (0,1)):
            nums=[];err=0
            for j,z in enumerate(zz):
                if z is None:nums.append(0);continue
                maximize=(j>=len(L))==bool(upper)
                bv,e=dct.get((z,int(maximize)),((-D if maximize else 0),0));err+=e
                nums.append((-bv*64+D-1)//D if maximize else (bv*64)//D)
            K=math.factorial(len(zz)+1)//(math.factorial(len(L))*math.factorial(len(R)))
            v=mean(tuple(sorted(nums[:len(L)])),tuple(sorted(nums[len(L):])),upper)
            tolerance=(U*K*err+D-1)//D
            row=(v*gap(a,b)-U*gap(a,y))*(1 if upper else -1)+tolerance
            if np.min(row)<0:out.append(row//np.gcd.reduce(abs(row)))
    return np.array(out,dtype=np.int64).reshape(-1,27)
def run_shard(item):
    j,ws=item
    with gzip.open(P/'mom'/f'{j:02}.gz','wt',compresslevel=2)as f:
        for w in ws:
            A,E=initial(w);_,order=termlists(windows(w));data=get_ratios(A,E,order);new=make_rows(w,data);A=np.unique(np.vstack((A,new)),axis=0)
            from farkas52 import prove
            fc=prove(A,E);lp49.matrices=lambda s:(A,E);lp49.directions=vectors;lp49.objectives=obj
            _,sp=lp49.solve(w) if not fc else (w,[])
            print(json.dumps([w,data,sp,fc],separators=(',',':')),file=f)
if __name__=='__main__':
    import csv
    from prev_restore44 import signature
    with (S51/'results/derivative_families.tsv').open()as f:fam={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status51']=='unresolved'}
    ws=sorted(words(),key=lambda w:(not any(signature(z)[0] in fam for z in [w,w[::-1]]),hashlib.sha256(('m'+w).encode()).digest()))[:850]
    inherit();(P/'mom').mkdir(exist_ok=True)
    with ProcessPoolExecutor(4)as pool:list(pool.map(run_shard,[(i,ws[i::16]) for i in range(4)]))
    (P/'mom.done').touch();print(sum(len(ws[i::16]) for i in range(4)),flush=True)
