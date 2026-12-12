from base51 import *
from marker49 import get
from support50 import full_rows
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from functools import lru_cache
import numpy as np,lp49,hashlib,csv
from prev_restore44 import signature
from scipy.sparse import csr_matrix
from verify_lp49 import D,N
# Include distances involving a nonanchor and an anchor, plus adjacent markers.
def pairs(w):
    f=[c for c in w if int(c)>=2]
    return [(a,b,sign) for a,b in combinations(range(15),2) if (f[a]=='2')!=(f[b]=='2') or b-a==1 for sign in [1,-1]]
def costs(w):
    idx=[j for j,c in enumerate(w) if int(c)>=2];t=np.arange(27);i0,i1=idx[0],idx[-1]
    return np.array([s*((t>=idx[a])&(t<idx[b])).astype(np.int64) for a,b,s in pairs(w)]),((t>=i0)&(t<i1)).astype(np.int64)
def worker(arg):
    j,words=arg;lp49.matrices=get;lp49.objectives=costs
    with gzip.open(P/'distance_lp'/f'{j:02}.gz','wt',compresslevel=2)as h:
        for w in words:
            d=pairs(w);lp49.directions=lambda:[(min(0,s),) for a,b,s in d]
            print(json.dumps(lp49.solve(w),separators=(',',':')),file=h)
def check(w,data):
    # Rebuild normalized distance rows directly in the 27 ordered full-word gaps.
    A,E=full_rows(w);M=np.vstack((A,E));ix=[j for j,c in enumerate(w) if c>'1']
    triples=[(a,b,s) for a in range(15) for b in range(a+1,15) if (w[ix[a]]=='2')!=(w[ix[b]]=='2') or a+1==b for s in (1,-1)]
    out=[min(s,0)*N for a,b,s in triples];norm=np.zeros(27,dtype=np.int64);norm[ix[0]:ix[-1]]=1
    goals=[];seen=set();rr=[];cc=[];vv=[];offset=[];mx=int(abs(M).max())
    for line,(z,b,h,weights) in enumerate(data):
        assert z not in seen and 0<=z<len(out);seen.add(z);a,c,s=triples[z]
        cost=np.zeros(27,dtype=np.int64);cost[ix[a]:ix[c]]=s;goals.append(cost)
        assert mx*sum(abs(v) for j,v in weights)+abs(h)+D<2**62 and len(weights)==len({j for j,v in weights})
        for j,v in weights:
            assert 0<=j<len(M) and (j>=len(A) or v>=0);rr.append(line);cc.append(j);vv.append(v)
        offset.append(h);out[z]=b
    if goals:
        mat=csr_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(len(goals),len(M)))
        res=np.asarray(goals)*D-mat@M-np.array(offset)[:,None]*norm
        for (z,b,h,*rest),mn in zip(data,res.min(axis=1)):assert b<=N*(h+2*min(0,int(mn)))//D
    return triples,out
def distrows(triples,values,flip):
    ds={}
    for (a,b,s),v in zip(triples,values):
        if flip:a,b=14-b,14-a
        item=ds.setdefault((a,b),[0,N])
        if s==1:item[0]=max(item[0],v)
        else:item[1]=min(item[1],-v)
    return [(a,b,lo,hi) for (a,b),(lo,hi) in sorted(ds.items()) if lo>0 or hi<N]
if __name__=='__main__':
    from extra import claims
    done=set().union(*(claims(mode,rev) for mode,rev in [('fresh',False),('reflect',True),('fresh_reverse',True),('fiber',False)]))
    with (S50/'results/derivative_families.tsv').open() as f:fam={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status50']=='unresolved'}
    def priority(w):return (all(signature(z)[0] not in fam for z in [w,w[::-1]]),hashlib.sha256(('g'+w).encode()).digest())
    ws=sorted(set(base())-done,key=priority)[:1800]
    (P/'distance.words').write_text(''.join(w+'\n' for w in sorted(ws)))
    (P/'distance_lp').mkdir(exist_ok=True)
    with ProcessPoolExecutor(5)as pool:list(pool.map(worker,[(i,ws[i::18]) for i in range(18)]))
    (P/'distance_lp.done').touch()
