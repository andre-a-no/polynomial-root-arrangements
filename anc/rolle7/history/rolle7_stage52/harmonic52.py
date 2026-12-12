"""Refine the nearest gaps using the logarithmic derivative at every critical root."""
from base52 import *
from regional52 import matrices as initial,inherit
from marker49 import get
from scipy.optimize._highspy import _core as core
from scipy.sparse import csr_matrix
from concurrent.futures import ProcessPoolExecutor
import numpy as np,math,lp49
from shape_bounds50 import vectors,obj
D=2**26
U=4096
def gap(a,b):
    v=np.zeros(27,dtype=np.int64);v[min(a,b):max(a,b)]=1;return v
def branches(w):
    result=[]
    for d in range(5): # degree at least three, the quadratic midpoint is already an equality
        xs=[i for i,c in enumerate(w) if int(c)==d]
        ys=[i for i,c in enumerate(w) if int(c)==d+1]
        for j,y in enumerate(ys):
            result.append(([gap(y,x) for x in xs[:j+1][::-1]],[gap(y,x) for x in xs[j+1:]]))
    return result
def ratio_terms(w):
    return [(u[0],v,s) for pair in branches(w) for u in pair for v in u[1:] for s in (1,-1)]
def model(M,na):
    lp=core.HighsLp();lp.num_col_=27;lp.num_row_=len(M);lp.col_lower_=np.zeros(27);lp.col_upper_=np.full(27,1e30);lp.col_cost_=np.zeros(27)
    lp.row_lower_=[0.]*(len(M)-1)+[1.];lp.row_upper_=[1e30]*na+[0.]*(len(M)-1-na)+[1.]
    sm=csr_matrix(M,dtype=float);mat=lp.a_matrix_;mat.format_=core.MatrixFormat.kRowwise;mat.start_=sm.indptr;mat.index_=sm.indices;mat.value_=sm.data
    opt=core._Highs();opt.setOptionValue('output_flag',False);opt.setOptionValue('threads',1);opt.setOptionValue('solver','simplex');opt.passModel(lp);return opt
def bounds(w,A,E):
    M=np.vstack((A,E));ix=np.arange(27,dtype=np.int32);mx=int(abs(M).max());proof=[];pairs=ratio_terms(w)
    # Reuse the solver and normalize each objective by its containing distance.
    # A true optimum is unnecessary. Any nonnegative dual on the inequality rows is valid.
    h=np.ones(27,dtype=np.int64);opt=model(np.vstack((M,h)),len(A))
    for k,(u,v,s) in enumerate(pairs):
        cost=u*s;trivial=0 if s==1 else -D
        # Fractional objective with the denominator bounded away from zero in this solve.
        # Solve the Charnes-Cooper normalized homogeneous LP by changing the last row.
        if k%2==0:
            for i in np.flatnonzero(h!=v):opt.changeCoeff(len(M),int(i),float(v[i]))
            h=v
        opt.changeColsCost(27,ix,cost.astype(float));opt.run()
        if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
        dr=np.array(opt.getSolution().row_dual)
        if not np.all(np.isfinite(dr)) or np.max(np.abs(dr))>1e5:continue
        dr[:len(A)]=np.maximum(dr[:len(A)],0);zz=np.rint(dr*D).astype(np.int64)
        b=min(D if s==1 else 0,int(zz[-1]));ids=np.flatnonzero(zz[:-1])
        if b<=trivial or mx*sum(abs(int(zz[i])) for i in ids)+D*4>=2**61:continue
        residual=D*cost-b*v
        if len(ids):residual-=zz[ids]@M[ids]
        e=max(0,-int(residual.min()))
        if e*100> D:continue
        proof.append([k,b,e,[[int(i),int(zz[i])] for i in ids]])
    return proof
def new_rows(w,proof):
    data={i:(b,e) for i,b,e,_ in proof};output=[];cursor=0
    for sides in branches(w):
        sums=[]
        for side in sides:
            lb=ub=D;el=eu=0
            for v in side[1:]:
                b,e=data.get(cursor,(0,0));lb+=b;el+=e;cursor+=1
                b,e=data.get(cursor,(-D,0));ub-=b;eu+=e;cursor+=1
            sums.append((lb,ub,el,eu))
        for i,j in [(0,1),(1,0)]:
            lower,_,errL,_=sums[i];_,upper,_,errU=sums[j]
            err=len(sides[j])*errL+len(sides[i])*errU
            m=D//U;row=((upper+m-1)//m)*sides[i][0]-(lower//m)*sides[j][0]+((err+m-1)//m)
            if np.min(row)<0:output.append(row//np.gcd.reduce(abs(row)))
    return np.array(output,dtype=np.int64).reshape(-1,27)
def run_shard(item):
    j,ws=item
    with gzip.open(P/'harm'/f'{j:02}.gz','wt',compresslevel=2)as f:
        for w in ws:
            A,E=initial(w);p=bounds(w,A,E);extra=new_rows(w,p)
            enriched=np.unique(np.vstack((A,extra)),axis=0)
            lp49.matrices=lambda s:(enriched,E);lp49.directions=vectors;lp49.objectives=obj
            _,supports=lp49.solve(w)
            print(json.dumps([w,p,supports],separators=(',',':')),file=f)
if __name__=='__main__':
    inherit();ws=words();(P/'harm').mkdir(exist_ok=True)
    with ProcessPoolExecutor(5)as pool:list(pool.map(run_shard,[(i,ws[i::32]) for i in range(32)]))
    (P/'harm.done').touch();print(len(ws),flush=True)
