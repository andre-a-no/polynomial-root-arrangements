"""Generate and round dual certificates for support bounds on the five critical gaps."""
from pathlib import Path
import gzip,json,itertools
from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize._highspy import _core as core
from linear49 import raw_rows
from concurrent.futures import ProcessPoolExecutor
R=Path(__file__).resolve().parent
SCALE=65536
DEN=2**28
@lru_cache(maxsize=1)
def directions():
    ds=set()
    for a in range(5):
        for b in range(a,5):
            if b-a<4:ds.add(tuple(int(a<=i<=b) for i in range(5)))
        for b in range(5):
            if a!=b:
                for k in (1,2,4):ds.add(tuple((k if i==a else -1 if i==b else 0) for i in range(5)))
    return sorted(ds|{tuple(-x for x in d) for d in ds})
@lru_cache(maxsize=1)
def extra_templates():
    rs=[]
    for d in range(6):
        n=7-d
        for k in range(1,n-1):
            # Project coordinate vectors of the largest k entries onto 1-perp.
            diag=[k]*(n-k)+[(n-1)*(n-k)]*k
            choices=[(diag,n*(n-k)),([0]*(n-k-1)+[k]*(k+1),k+1)]
            if k==1:
                for power in (1,2):
                    for zeros in range(n-2):
                        v=[0]*zeros+[i**power for i in range(1,n-zeros)]
                        v.append(-sum(v));choices.append(([x*x for x in v],sum(x*x for x in v)))
            for weights,total in choices:
                for flip in [False,True]:
                    v=np.zeros((7,7),dtype=np.int64)
                    v[d,:n]=[-x for x in (weights[::-1] if flip else weights)]
                    if flip:v[d+1,:k]=total;v=-v
                    else:v[d+1,n-1-k:n-1]=total
                    rs.append(v)
    return np.stack(rs)
def matrices(w):
    A,E=raw_rows(w);slots=[(int(c),w[:i].count(c)) for i,c in enumerate(w)]
    v=extra_templates()[:,[i for i,j in slots],[j for i,j in slots]]
    assert np.all(v.sum(axis=1)==0)
    A=np.vstack([A,np.cumsum(v[:,::-1],axis=1)[:,-2::-1]])
    A=A[np.min(A,axis=1)<0]
    A=A//np.gcd.reduce(np.abs(A),axis=1)[:,None]
    return np.unique(A,axis=0),E
def objectives(w):
    indices=[i for i,c in enumerate(w) if c=='1']
    basis=np.zeros((5,27),dtype=np.int64)
    for k in range(5):basis[k,indices[k]:indices[k+1]]=1
    return np.asarray(directions(),dtype=np.int64)@basis,basis.sum(axis=0)
def proof_bound(M,c,h,terms):
    v=np.asarray([q for i,q in terms],dtype=object)
    rr=M[[i for i,q in terms]].astype(object)
    residual=DEN*c-v@rr if len(v) else DEN*c
    # h*B is separated below. An error in any component is paid for by span(P) <= 2 span(Q).
    return residual
def solve(w):
    A,E=matrices(w);costs,h=objectives(w);M=np.vstack((A,E,h));m=len(M)
    lp=core.HighsLp();lp.num_col_=27;lp.num_row_=m;lp.col_lower_=np.zeros(27);lp.col_upper_=np.full(27,1e30);lp.col_cost_=costs[0].astype(float)
    lp.row_lower_=[0.]*(m-1)+[1.];lp.row_upper_=[1e30]*len(A)+[0.]*len(E)+[1.]
    s=csr_matrix(M,dtype=float);mat=lp.a_matrix_;mat.format_=core.MatrixFormat.kRowwise;mat.start_=s.indptr;mat.index_=s.indices;mat.value_=s.data
    model=core._Highs();model.setOptionValue('output_flag',False);model.setOptionValue('threads',1);model.setOptionValue('solver','simplex');model.passModel(lp)
    out=[];idx=np.arange(27,dtype=np.int32)
    for i,c in enumerate(costs):
        model.changeColsCost(27,idx,c.astype(float));model.run()
        if model.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
        dr=np.array(model.getSolution().row_dual)
        if not np.all(np.isfinite(dr)) or np.max(np.abs(dr))>1e5:continue
        dr[:len(A)]=np.maximum(dr[:len(A)],0);coeff=np.rint(dr*DEN).astype(np.int64)
        ids=np.flatnonzero(coeff);b=int(coeff[-1])
        # Exact int64 multiplication after a conservative absolute-value check.
        if int(np.max(np.abs(M)))*sum(abs(int(coeff[j])) for j in ids) >= 2**61:continue
        residual=DEN*c-coeff[ids]@M[ids]
        penalty=max(0,-int(residual.min()))
        bound=(SCALE*(b-2*penalty))//DEN
        if bound>min(directions()[i])*SCALE:
            terms=[[int(j),int(coeff[j])] for j in ids if j<m-1]
            out.append([i,int(bound),b,terms])
    return w,out
def write_shard(args):
    j,words=args;f=R/'lp'/f'{j:02}.jsonl.gz';n=0
    with gzip.open(f,'wt',compresslevel=3) as out:
        for w in words:
            key,cuts=solve(w);n+=len(cuts);out.write(json.dumps([key,cuts],separators=(',',':'))+'\n')
    return len(words),n
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        w=Path('base.txt').read_text().split()[22];print(len(solve(w)[1]),len(directions()));raise SystemExit
    (R/'lp').mkdir(exist_ok=True);words=(R/'base.txt').read_text().split()
    with ProcessPoolExecutor(5) as pool:
        for n,k in pool.map(write_shard,[(i,words[i::32]) for i in range(32)]):print('certified projected bounds',n,k,flush=True)
    (R/'lp/done').write_text('complete\n')
