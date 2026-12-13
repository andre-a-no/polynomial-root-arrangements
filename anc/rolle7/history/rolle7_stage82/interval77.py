"""Exact signs on unions of adjacent dyadic cells, using de Casteljau subdivision."""
from functools import lru_cache
from itertools import groupby
from math import comb
from cells73 import conformal,features,mid_sign,signature
FEATURES=set(features())

@lru_cache(maxsize=150000)
def coefficients(poly,d,bits,index):
    if bits==0:
        return tuple(sum(poly[d+k]*comb(d+k,d)*comb(h,k)*(105//comb(7,k))
                         for k in range(min(h,7-d)+1)) for h in range(8))
    row=coefficients(poly,d,bits-1,index//2)
    right=bool(index%2);out=[]
    for i in range(8):
        out.append(row[-1 if right else 0]<<(7-i))
        row=tuple(x+y for x,y in zip(row,row[1:]))
    return tuple(reversed(out)) if right else tuple(out)

@lru_cache(maxsize=60000)
def block(a,b,c,bits,index,f):
    if f[0]=='L':
        weights=f[1:];assert len(weights)==8 and all(type(v) is int for v in weights)
        signs=[s*v for s,v in zip(b,weights)]
        if min(signs)<0 or max(signs)<=0:return False
        orientation=-1;terms=[(d,v) for d,v in enumerate(weights) if v]
    else:
        assert f in FEATURES
        i,j,e=f;s=mid_sign(b,f)
        if s is None:return False
        orientation=-s;terms=[(i,comb(7,j))]
        if e:terms.append((j,e*comb(7,i)))
    for sign in ((orientation,) if orientation else (1,-1)):
        strict=False
        for p in conformal(a,c):
            parts=[(coefficients(p,d,bits,index),v*sign) for d,v in terms]
            value=tuple(sum(row[h]*m for row,m in parts) for h in range(8))
            if min(value)<0:break
            if value[0]>0 and value[-1]>0:strict=True
        else:
            if orientation or strict:return True
    return False

def verify_seeds(word,N,seeds,L,H,offset):
    assert N in (16,64,256,1024);total=0
    for key,sg,end,proof in seeds:
        assert len(key)==3 and type(end) is int and 0<=end<=N and sg in (-1,1)
        index=offset(key);a,b,c=[signature(word,i) for i in key]
        start,stop=(0,end) if sg==1 else (end,N)
        if isinstance(proof,dict):
            assert set(proof)=={'runs'}
            groups=proof['runs']
            assert all(type(count) is int and count>0 for count,f in groups)
        else:
            groups=[(sum(1 for _ in group),f) for f,group in groupby(map(tuple,proof))]
        assert sum(count for count,f in groups)==stop-start
        def cover(n,m,begin,end,feature):
            l=m*(N>>n);h=(m+1)*(N>>n)
            if h<=begin or end<=l:return
            if begin<=l and h<=end and block(a,b,c,n,m,feature):return
            assert h-l>1,(word,key,begin,end,feature)
            cover(n+1,2*m,begin,end,feature);cover(n+1,2*m+1,begin,end,feature)
        for length,f in groups:
            cover(0,0,start,start+length,tuple(f));start+=length
        total+=stop-(0 if sg==1 else end)
        if sg==1:L[index]=max(L[index],end*(1024//N))
        else:H[index]=min(H[index],end*(1024//N))
    return total
