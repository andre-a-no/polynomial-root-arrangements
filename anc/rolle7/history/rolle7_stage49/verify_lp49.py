"""Reconstruct the inequalities on marker positions and verify integer LP multipliers."""
import itertools,math
from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix
N=65536
D=2**28

@lru_cache(maxsize=1)
def layer_rows():
    # Flatten the layers of seven, six, ..., one roots; x and y are adjacent layers.
    rows=[];eqs=[]
    def term(positions,values):
        v=np.zeros(28,dtype=np.int64)
        for p,a in zip(positions,values):v[p]+=a
        return v
    for n in range(7,1,-1):
        start=sum(range(n+1,8));x=list(range(start,start+n));y=list(range(start+n,start+2*n-1))
        eqs.append(term(x+y,[n-1]*n+[-n]*(n-1)))
        for j,u in enumerate(y):
            for side,near,opposite,s in [(x[:j+1][::-1],x[j+1],n-1-j,1),(x[j+1:],x[j],j+1,-1)]:
                for size in range(1,len(side)+1):
                    for tip in ([1] if size==1 else [1,2,4,8]):
                        weights=[tip]+[1]*(size-1);c=sum(weights)**2
                        squares=[opposite*a*a for a in weights]
                        rows.append(s*term([u,near]+side[:size],[c+sum(squares),-c]+[-a for a in squares]))
        for k in range(1,n-1):
            # Diagonals of three kinds of projections to subspaces of the centered hyperplane.
            data=[([0]*(n-k-1)+[k]*(k+1),k+1),
                  ([k]*(n-k)+[(n-1)*(n-k)]*k,n*(n-k))]
            if k==1:
                for length in range(2,n):
                    for power in (1,2):
                        v=[0]*(n-length-1)+[i**power for i in range(1,length+1)]
                        v.append(-sum(v));p=[a*a for a in v];data.append((p,sum(p)))
            for weights,den in data:
                rows.append(term(y[-k:]+x,[den]*k+[-a for a in weights]))
                rows.append(term(x+y[:k],weights[::-1]+[-den]*k))
    return np.array(rows),np.array(eqs)

def matrices(word):
    blocks=[[j for j,ch in enumerate(word) if ch==str(d)] for d in range(7)]
    assert list(map(len,blocks))==list(range(7,0,-1))
    marker=np.argsort(np.asarray(sum(blocks,[])))
    raw,eq=layer_rows()
    extra=[]
    for a,b in itertools.combinations(sorted(sum(blocks[1:],[])),2):
        plus_a=sum(j>a for j in blocks[0])%2==0
        plus_b=sum(j>b for j in blocks[0])%2==0
        middle=[j for j in blocks[1] if a<j<b]
        if plus_a==plus_b or len(middle)!=1:continue
        c,=middle;L=sum(j<=a for j in blocks[1]);R=sum(j>=b for j in blocks[1])
        # Sign of integral is (-1)^R times sign of weighted mean minus inner root.
        below=plus_b!=(R%2==1)
        if below:u,v=(L+1,L+int(b in blocks[1])+2)
        else:u,v=(1+int(a in blocks[1]),int(a in blocks[1])+R+2)
        line=np.zeros(28,dtype=np.int64);line[a]=v-u;line[b]=u;line[c]=-v
        extra.append(line if below else -line)
    V=raw[:,marker]
    if extra:V=np.vstack((V,extra))
    assert np.all(V.sum(axis=1)==0)
    A=-V.cumsum(axis=1)[:,:-1];A=A[(A<0).any(axis=1)]
    A=np.unique(A//np.gcd.reduce(abs(A),axis=1)[:,None],axis=0)
    return A,-eq[:,marker].cumsum(axis=1)[:,:-1]

@lru_cache(maxsize=1)
def dirs():
    Dset=set()
    for i in range(5):
        for j in range(5):
            if i<=j and j-i+1<5:Dset.add(tuple(int(i<=k<=j) for k in range(5)))
            if i!=j:
                for coeff in [1,2,4]:Dset.add(tuple(coeff*int(k==i)-int(k==j) for k in range(5)))
    return sorted(Dset|{tuple(-x for x in d) for d in Dset})

def certified(word,cuts):
    A,E=matrices(word);M=np.vstack((A,E));q=[i for i,c in enumerate(word) if c=='1']
    basis=np.array([[int(a<=i<b) for i in range(27)] for a,b in zip(q,q[1:])]);h=basis.sum(axis=0)
    bounds=[min(v)*N for v in dirs()]
    if not cuts:return bounds
    rows=[];cols=[];vals=[];targets=[];offsets=[];seen=set()
    for t,(key,floor,b,terms) in enumerate(cuts):
        assert key not in seen and 0<=key<len(bounds);seen.add(key)
        used=set();limit=abs(b)+D*4
        for j,v in terms:
            assert j not in used and 0<=j<len(M) and (j>=len(A) or v>=0);used.add(j)
            rows.append(t);cols.append(j);vals.append(v)
        limit+=int(abs(M).max())*sum(abs(v) for j,v in terms)
        assert limit<2**62
        targets.append(dirs()[key]);offsets.append(b)
        bounds[key]=floor
    multipliers=csr_matrix((np.array(vals,dtype=np.int64),(rows,cols)),shape=(len(cuts),len(M)))
    residual=D*(np.array(targets,dtype=np.int64)@basis)-multipliers@M-np.asarray(offsets)[:,None]*h
    for (key,floor,b,_),v in zip(cuts,residual):
        assert floor<=((b-2*max(0,-int(v.min())))*N)//D,(word,key)
    return bounds

if __name__=='__main__':
    from lp49 import matrices as other,solve
    from pathlib import Path
    words=Path('base.txt').read_text().split()
    for w in words[::269]:
        assert all(np.array_equal(a,b) for a,b in zip(matrices(w),other(w))),w
        assert certified(*solve(w))
    print('independent cut generators agree on sample')
