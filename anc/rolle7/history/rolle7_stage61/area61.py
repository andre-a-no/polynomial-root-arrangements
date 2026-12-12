"""Eliminate two endpoint zeros from the integral between critical values."""
from functools import lru_cache
from itertools import product,combinations
from math import comb
from contextlib import contextmanager
import root57 as root,polar61 as polar

def coefficients(ys):
    c=[1]
    for y in ys:c=[a-y*b for a,b in zip([0]+c,c+[0])]
    return c
def scale(k):return 420//((k+2)*(k+3))
def value(ys,d):return sum(scale(k)*v*d**k for k,v in enumerate(coefficients(ys)))
def C(n,k):return comb(n,k) if 0<=k<=n else 0
@lru_cache(maxsize=18000)
def envelope(l,h,a,b):
    r=len(l);mid=[(u+v)//2 for u,v in zip(l,h)];t=(a+b)//2
    gy=[-value(mid[:i]+mid[i+1:],t) for i in range(r)]
    gd=sum(k*scale(k)*v*t**(k-1) for k,v in enumerate(coefficients(mid)) if k)
    bs=[[12//comb(r,k)*sum(C(j,i)*C(r-j,k-i)*a**(k-i)*b**i for i in range(k+1)) for k in range(r+1)] for j in range(r+1)]
    lows=[];highs=[]
    for y in product(*[(i,) if i==j else (i,j) for i,j in zip(l,h)]):
        co=[scale(k)*v for k,v in enumerate(coefficients(y))]
        offset=12*sum(m*x for m,x in zip(gy,y))
        zs=[sum(u*v for u,v in zip(bl,co))-offset-(12//r)*gd*((r-j)*a+j*b) for j,bl in enumerate(bs)]
        lows.append(min(zs));highs.append(max(zs))
    return gd,gy,min(lows),max(highs)
def constraints(w,l,h,q):
    rows=[]
    for n in range(3,7):
        ix=root.roots(w,n);above=root.roots(w,n+1)
        for ia,ib in combinations(range(n),2):
            if ib-ia<2:continue
            a,b=ix[ia],ix[ib];sa=(-1)**sum(j>a for j in above);sb=(-1)**sum(j>b for j in above)
            if sa==sb:continue
            others=[i for i in ix if i!=a and i!=b]
            da=max(0,l[b]-h[a]);db=h[b]-l[a]
            low=tuple(max(0,l[i]-h[a]) if i>a else l[i]-h[a] for i in others)
            high=tuple(min(0,h[i]-l[a]) if i<a else h[i]-l[a] for i in others)
            if da>db or any(x>y for x,y in zip(low,high)):return [tuple([0]*33+[-1])]
            gd,gy,v,z=envelope(low,high,da,db)
            row=[0]*34;row[b]=12*q*gd;row[a]=-row[b]
            for i,s in zip(others,gy):row[i]=12*q*s;row[a]-=row[i]
            row=[sa*i for i in row];row[-1]+=z if sa>0 else -v;rows.append(root.norm(row))
    return rows

@contextmanager
def enhanced():
    original=polar.model
    def model(w,l,h,q,use):return root.Data(w,original(w,l,h,q,use).rows+constraints(w,l,h,q))
    polar.model=model
    try:yield
    finally:polar.model=original

def search(w,q=1024,depth=5,rounds=6,sub=4):
    with enhanced():return polar.search(w,q,depth,rounds,sub)
def replay(w,p):
    with enhanced():return polar.replay(w,p)
