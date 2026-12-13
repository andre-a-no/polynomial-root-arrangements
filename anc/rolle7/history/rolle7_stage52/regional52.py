from base52 import *
from verify49 import parent_data
from dynamic import rules,CLUSTERS
from cover49 import allowed,domains
from shape_bounds50 import obj,vectors
from marker49 import get
from itertools import product
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np,lp49
@lru_cache(maxsize=1)
def inherit():return parent_data(S49/'stage48.zip')[-1]
def rows(w):
    reg,old,db=inherit();ks=rules(w,reg);left=allowed(w,ks[-2],db,old,False);right=allowed(w[::-1],ks[-1],db,old,False)
    assert left and right
    q=[j for j,c in enumerate(w) if c=='1']
    def gap(a,b):
        x=np.zeros(27,dtype=np.int64);x[q[a]:q[b]]=1;return x
    total=gap(0,5);rs=[]
    for a,b,seg in [(0,4,left),(1,5,right)]:
        lo=min(v[0] for v in seg);hi=max(v[1] for v in seg)
        rs.extend([65536*gap(a,b)-lo*total,hi*total-65536*gap(a,b)])
    for (a,n),k in zip(CLUSTERS,ks):
        b=a+n-1
        if not k or (a>0 and b<5):continue
        neigh=gap(b,b+1) if a==0 else gap(a-1,a)
        rs.append((k-1)*gap(a,b)-neigh)
    rs=[r//np.gcd.reduce(abs(r)) for r in rs if np.min(r)<0]
    return np.array(rs,dtype=np.int64).reshape(-1,27)
def matrices(w):
    a,e=get(w);return np.unique(np.vstack([a,rows(w)]),axis=0),e
def shard(item):
    j,ws=item;lp49.matrices=matrices;lp49.directions=vectors;lp49.objectives=obj
    with gzip.open(P/'regional'/f'{j:02}.gz','wt',compresslevel=2)as f:
        for w in ws:print(json.dumps(lp49.solve(w),separators=(',',':')),file=f)
if __name__=='__main__':
    inherit();ws=words();(P/'regional').mkdir(exist_ok=True)
    with ProcessPoolExecutor(5)as pool:list(pool.map(shard,[(i,ws[i::24]) for i in range(24)]))
    (P/'regional.done').touch();print(len(ws),flush=True)
