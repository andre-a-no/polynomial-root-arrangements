from base50 import *
from verify_lp49 import matrices,dirs,D,N
import itertools,numpy as np
from scipy.sparse import csr_matrix
def full_rows(w):
    A,E=matrices(w);rs=[]
    for layer in range(6):
        indices=[i for i,c in enumerate(w) if int(c)==layer]
        crit=[i for i,c in enumerate(w) if int(c)==layer+1]
        signs=[0 if i in indices else 1-2*(sum(j>i for j in indices)%2) for i in range(28)]
        for a,b in itertools.combinations(range(28),2):
            cmp=signs[b]-signs[a]
            if not cmp and signs[a]:continue
            mid=[j for j in crit if a<j<b]
            if len(mid)!=1:continue
            k=mid[0];L=sum(j<=a for j in crit);R=sum(j>=b for j in crit)
            sgn=cmp if R%2==0 else -cmp
            for sign,num,den in [(1,L+1,L+int(b in crit)+2),(-1,1+int(a in crit),int(a in crit)+R+2)]:
                if sign*sgn<0:continue
                row=np.zeros(28,dtype=np.int64);row[a]=den-num;row[b]=num;row[k]=-den
                rs.append(-sign*np.cumsum(row)[:-1])
    mat=np.vstack([A,*rs]);mat=mat[(mat<0).any(axis=1)]
    return np.unique(mat//np.gcd.reduce(abs(mat),axis=1)[:,None],axis=0),E
def chart_directions():
    ds=set()
    for i in range(4):
        for j in range(i+1,5):
            if j-i<4:ds.add(tuple(int(i<=k<j) for k in range(4)))
        for j in set(range(4))-{i}:
            for n in [1,2]:ds.add(tuple(n*int(k==i)-int(k==j) for k in range(4)))
    return sorted(ds|{tuple(-k for k in row) for row in ds})
def check(w,proof,chart=False):
    directions=chart_directions() if chart else dirs()
    A,E=full_rows(w);M=np.vstack((A,E));idx=[i for i,c in enumerate(w) if c==('2' if chart else '1')]
    basis=np.array([[int(a<=i<b) for i in range(27)] for a,b in zip(idx,idx[1:])]);norm=basis.sum(axis=0)
    out=[min(d)*N for d in directions];used=set();cost=[];scale=[];rr=[];cc=[];vv=[];mm=int(np.abs(M).max())
    for z,(i,value,b,weights) in enumerate(proof):
        assert 0<=i<len(out) and i not in used;used.add(i);assert len(weights)==len({j for j,v in weights})
        for j,v in weights:
            assert 0<=j<len(M) and (j>=len(A) or v>=0);rr.append(z);cc.append(j);vv.append(v)
        assert mm*sum(abs(v) for j,v in weights)+abs(b)+4*D<2**62
        cost.append(directions[i]);scale.append(b);out[i]=value
    if proof:
        W=csr_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(len(proof),len(M)))
        r=D*(np.array(cost)@basis)-W@M-np.array(scale)[:,None]*norm
        for (i,value,b,_),mn in zip(proof,r.min(axis=1)):
            assert value<=N*(b+2*min(0,int(mn)))//D
    return out
def validate_file(path):
    chart=path.parent.name=='shape_lp'
    n=k=0
    with gzip.open(path,'rt')as f:
        for w,proof in map(json.loads,f):check(w,proof,chart);n+=1;k+=len(proof)
    return n,k
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    import time
    chart=sys.argv[1:]==['chart']
    if chart:
        while not (P/'shape_lp.done').exists():time.sleep(2)
    folder=P/('shape_lp' if chart else 'layers')
    with ProcessPoolExecutor(4) as pool:
        res=list(pool.map(validate_file,sorted(folder.glob('*.jsonl.gz'))))
    report=[sum(a for a,b in res),sum(b for a,b in res)]
    (P/('shape_support.done' if chart else 'support.done')).write_text(json.dumps(report))
    print(report,flush=True)
