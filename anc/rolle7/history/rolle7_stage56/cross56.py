"""Cross-interval comparison of the two common integration constants."""
from model56 import *
from descartes55 import interval
from math import comb
import numpy as np
@lru_cache(maxsize=3)
def controls(geom):
    n,one,X,known,p=primitives(geom);assert geom[-1][0]==2
    # Global scaling applies to both P and P', so their free slopes remain comparable.
    g=gcd(*(abs(v) for c in p for v in c.values()))
    p=[{e:v//g for e,v in c.items()} for c in p]
    @lru_cache(None)
    def pw(i,k):return times(X[i],pw(i,k-1)) if k else one
    out=[]
    for layer in (0,1):
        deg=7-layer;poly=differential(p,layer);spec=[];values=[];weights=[]
        for a,b in combinations(range(len(X)),2):
            for i in range(deg+1):
                # Each endpoint is represented once, using a fixed incident interval.
                if (i==0 and b!=a+1) or (i==deg and (a!=b-1 or b!=len(X)-1)):continue
                ls=[]
                for k,coef in enumerate(poly):
                    if not coef:continue
                    co=plus(*(scale(times(pw(a,k-h),pw(b,h)),comb(i,h)*comb(deg-i,k-h)) for h in range(max(0,k-deg+i),min(i,k)+1)))
                    ls.append(scale(times(coef,co),420//comb(deg,k)))
                v=plus(*ls);spec.append((a,b,i));values.append(v)
                ws=[0]*len(X);ws[a]=deg-i;ws[b]=i;weights.append(tuple(ws))
        out.append((tuple(spec),values,weights))
    H,G=out;dx=[plus(*(scale(x,c) for x,c in zip(X,ws))) for ws in H[2]]
    pairs=list(combinations(range(len(H[0])),2));return n,X,H,G,dx,pairs
def geometry(geom,pos):
    n,X,H,G,dx,pairs=controls(geom);return geo_rank(geom,tuple(np.argsort(pos).tolist()))
@lru_cache(maxsize=20)
def geo_rank(geom,rank):
    n,X,H,G,dx,ps=controls(geom);ab=np.asarray(ps);A,B=ab.T;w=np.asarray(H[2],dtype=int)
    cum=w[:,list(rank)].cumsum(1)[:,:-1];d=cum[A]-cum[B]
    # If all prefix differences are nonnegative then the first barycentre lies to the left.
    orient=np.where(np.all(d>=0,axis=1)&np.any(d>0,axis=1),1,np.where(np.all(d<=0,axis=1)&np.any(d<0,axis=1),-1,0))
    return A,B,orient
def signs(w,geom,pos):
    n,X,H,G,dx,ps=controls(geom)
    vals={(a,b):interval(w,pos[a],pos[b]) for a,b in combinations(range(len(X)),2)}
    s,t=[np.array([vals[a,b][d][i] for a,b,i in data[0]],dtype=np.int8) for d,data in enumerate((H,G))]
    A,B,orientation=geometry(geom,pos);op=(s[A]!=2)&(s[B]!=2)&(s[A]!=s[B])&(s[A]*s[B]<=0)
    # Endpoint signs may be exactly zero when a marker is a root of P.
    directions=np.sign(s[B]-s[A])*orientation*op
    return np.concatenate([np.where(np.abs(t)==1,t,0),directions]),orientation
@lru_cache(maxsize=40000)
def form(geom,i,orientation):
    n,X,H,G,dx,ps=controls(geom)
    if i<len(G[0]):return G[1][i],{(0,)*n:1},0
    a,b=ps[i-len(G[0])]
    return scale(plus(H[1][b],scale(H[1][a],-1)),7*orientation),scale(plus(dx[b],scale(dx[a],-1)),orientation),1
def inequality(geom,lo,hi,orientation):
    n,X,H,G,dx,ps=controls(geom);k=len(G[0])
    def get(i):return form(geom,i,0 if i<k else int(orientation[i-k]))
    a,u,d=get(lo);b,v,e=get(hi)
    return 6+d+e,plus(times(b,u),scale(times(a,v),-1))
@lru_cache(maxsize=3)
def probes(geom):
    n,X,H,G,dx,ps=controls(geom);rnd=np.random.default_rng(56821)
    pts=np.vstack((np.ones(n),np.exp(rnd.uniform(-2.8,2.8,(37,n))),np.exp(rnd.uniform(-.7,.7,(20,n)))))
    pts/=pts.sum(axis=1,keepdims=True)
    def table(polys,d):
        ex,ix=basis(n,d);B=np.array([np.prod(pts**np.array(e),axis=1) for e in ex]);return np.array([[p.get(e,0) for e in ex] for p in polys],dtype=float)@B
    h=table(H[1],7);g=table(G[1],6);x=table(dx,1);a,b=np.asarray(ps).T
    with np.errstate(divide='ignore',invalid='ignore'):
        v=7*(h[b]-h[a])/(x[b]-x[a])
    return np.nan_to_num(np.vstack((g,v)),posinf=0,neginf=0)
def nominate(geom,sg):
    vals=probes(geom);lower=np.flatnonzero(sg<0);upper=np.flatnonzero(sg>0)
    if not len(lower) or not len(upper):return []
    lo=lower[np.argmax(vals[lower],axis=0)];hi=upper[np.argmin(vals[upper],axis=0)]
    cols=np.arange(len(lo));sel=vals[lo,cols]>=vals[hi,cols]-1e-14
    return sorted(set(zip(map(int,lo[sel]),map(int,hi[sel]))))
