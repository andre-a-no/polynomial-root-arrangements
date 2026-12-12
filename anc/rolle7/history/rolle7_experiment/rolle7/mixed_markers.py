"""The existing joint-marker method applied to two different derivatives.

Seven positive gaps encode six roots of Q=P' and two moving markers. Each
marker satisfies its own derivative equation. Accepted identities use the
unchanged exact polynomial-cone verifier.
"""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,polynomial_cone as pc
NV=7
PAIRS=((1,2,2,1),(1,2,2,2),(1,2,3,1),(2,1,3,1),(2,2,3,1))

def signatures(word):
    tail,ms=p.signature(word);pos=[[i for i,c in enumerate(word) if c==str(j)] for j in range(7)]
    z=lambda j,i:(-1)**word[pos[j+1][i]+1:].count('0')
    return [(tail,ms,j,i,z(j,i),k,l,z(k,l)) for j,i,k,l in PAIRS]

def reflected(key):
    t,s,j,i,a,k,l,b=key
    return (t[::-1],-s,j,5-j-i,-a,k,5-k-l,-b)

@lru_cache(maxsize=64)
def model(gap0,gap1,first,j,k):
    from flint import fmpq_mpoly_ctx
    ctx=fmpq_mpoly_ctx.get(tuple('g'+str(i) for i in range(NV))+('x',));*G,x=ctx.gens();zero=ctx.constant(0)
    def at(poly,t):return poly.compose(*G,t)
    def convert(poly):
        d=poly.to_dict()
        if any(m[-1] for m in d):raise ValueError('Unexpected x dependence')
        return p.primitive({tuple(int(i) for i in m[:-1]):F(int(c.p),int(c.q)) for m,c in d.items()})
    events=[]
    for i in range(6):
        events.append(('root',i))
        for idx in (first,1-first):
            if (gap0,gap1)[idx]==i:events.append(('marker',idx))
    coordinates=[zero]
    for g in G:coordinates.append(coordinates[-1]+g)
    R=[None]*6;T=[None]*2
    for (kind,i),v in zip(events,coordinates):
        if kind=='root':R[i]=v
        else:T[i]=v
    Q=ctx.constant(1)
    for r in R:Q*=x-r
    D=[Q]
    for _ in range(5):D.append(D[-1].derivative('x'))
    ant=Q.integral('x');mu=sum(R,zero)/6;H=[at(ant,r) for r in R];hm=at(ant,mu);ht=[at(ant,t) for t in T]
    E=[convert(at(D[j],T[0])),convert(at(D[k],T[1]))];B=[];names=[]
    def append(poly,name):B.append(convert(poly));names.append(name)
    for i in(0,2,4):
        for l in(1,3,5):
            if abs(i-l)!=1:append((H[i]-H[l])/(R[max(i,l)]-R[min(i,l)])**3,('critical',i,l))
    for d in range(2,6):
        for i,r in enumerate(R):append(at(D[d],r),('root_sign',d,i))
    for d in range(5):append(at(D[d],mu),('mean_sign',d))
    for i,r in enumerate(R):append(mu-r,('mean_position',i));append((hm-H[i])/(mu-r)**2,('mean_height',i))
    for idx,t in enumerate(T):
        for i,r in enumerate(R):append(t-r,('marker_position',idx,i));append((ht[idx]-H[i])/(t-r)**2,('marker_height',idx,i))
        for d in range(6):
            if d!=(j,k)[idx]:append(at(D[d],t),('marker_sign',idx,d))
        append(t-mu,('marker_mean_position',idx));append((ht[idx]-hm)/(t-mu),('marker_mean_height',idx))
    append((ht[1]-ht[0])/(T[1]-T[0]),('pair_height',))
    return E,B,names

def constraints(key):
    tail,ms,j,i,z0,k,l,z1=key
    if not 1<=j<k<=4 or not 0<=i<6-j or not 0<=l<6-k or any(s not in(-1,1) for s in(ms,z0,z1)):
        raise ValueError('Invalid mixed-marker key')
    pos=[[a for a,c in enumerate(tail) if c==str(d)] for d in range(6)];marks=(pos[j][i],pos[k][l]);mean=pos[5][0];zs=(z0,z1)
    gaps=[sum(r<m for r in pos[0])-1 for m in marks];first=int(marks[1]<marks[0]);E,B,names=model(*gaps,first,j,k);out=[]
    for q,name in zip(B,names):
        kind=name[0];s=1
        if kind=='root_sign':d,i=name[1:];s=(-1)**sum(r>pos[0][i] for r in pos[d])
        elif kind=='mean_sign':s=(-1)**sum(r>mean for r in pos[name[1]])
        elif kind=='mean_position':s=1 if mean>pos[0][name[1]] else -1
        elif kind=='mean_height':
            i=name[1];s=ms
            if(s==1 and i%2==0) or(s==-1 and i%2==1):continue
        elif kind=='marker_position':idx,i=name[1:];s=1 if marks[idx]>pos[0][i] else -1
        elif kind=='marker_height':
            idx,i=name[1:];s=zs[idx]
            if(s==1 and i%2==0) or(s==-1 and i%2==1):continue
        elif kind=='marker_sign':idx,d=name[1:];s=(-1)**sum(r>marks[idx] for r in pos[d])
        elif kind=='marker_mean_position':s=1 if marks[name[1]]>mean else -1
        elif kind=='marker_mean_height':
            idx=name[1]
            if zs[idx]==ms:continue
            s=zs[idx]*(1 if marks[idx]>mean else -1)
        elif kind=='pair_height':
            if z0==z1:continue
            s=z1*(1 if marks[1]>marks[0] else -1)
        out.append(p.scale(q,s))
    return E,out

def verify(key,certificate):pc.verify(*constraints(key),NV,certificate)

def solve(key,degree=5,seconds=2,primal=False):
    import numpy as np
    from .scaled_primitive import numerical_roots
    r=numerical_roots(key[0]);Q=np.poly(r);t=np.sort(np.roots(np.polyder(Q,key[2])).real)[key[3]];u=np.sort(np.roots(np.polyder(Q,key[5])).real)[key[6]]
    gaps=np.diff(np.sort(np.r_[r,t,u]));scales=np.sqrt(np.maximum(gaps,1e-15))
    return (pc.solve_primal if primal else pc.solve)(*constraints(key),NV,degree,seconds,scales=scales)
