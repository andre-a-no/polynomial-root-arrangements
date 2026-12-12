"""Independent integer replay for simultaneous derivative signs at two interior roots."""
from functools import lru_cache
from cells73 import signature,conformal,controls,features,barrier,linear_barrier

def one(left,s,right,m,f):
    if f is None:return False
    f=tuple(f)
    if f[0]=='L':return linear_barrier(left,s,right,m,16,f[1:])
    assert f in set(features())
    return barrier(left,s,right,m,16,f)

@lru_cache(120000)
def joint(l,b,c,r,m,n,weights):
    assert len(weights)==16 and all(type(t) is int for t in weights)
    expected=[s*v for s,v in zip(b+c,weights)]
    if min(expected)<0 or max(expected)<=0:return False
    for p in conformal(l,r):
        maxima=[]
        for cell,lam in ((m,weights[:8]),(n,weights[8:])):
            u=[0]*8
            for d,x in enumerate(lam):
                if x:
                    for h,z in enumerate(controls(p,d,cell,16)):u[h]+=x*z
            maxima.append(max(u))
        if sum(maxima)>0:return False
    return True

def check(w,data):
    inds,proof=data
    assert len(inds)==4 and all(0<=t<28 for t in inds) and all(i<j for i,j in zip(inds,inds[1:]))
    l,b,c,r=(signature(w,t) for t in inds)
    first,second,joined=proof
    assert len(first)==len(second)==16
    for sig,arr in ((b,first),(c,second)):
        for m,f in enumerate(arr):
            if f is not None:assert one(l,sig,r,m,f)
    pairs={(m,n):tuple(weights) for m,n,weights in joined}
    tested=0
    for m in range(16):
        for n in range(m,16):
            if first[m] is None and second[n] is None:
                assert (m,n) in pairs and joint(l,b,c,r,m,n,pairs[m,n])
                tested+=1
    assert tested==len(joined)==len(pairs)
    return 136
