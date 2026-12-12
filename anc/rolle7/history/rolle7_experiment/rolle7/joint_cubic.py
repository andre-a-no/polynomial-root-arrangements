"""Two independent moving cubic roots and the third from the common mean.

Seven positive gaps encode the sextic roots plus the first and last cubic
markers. Two Vieta equations impose the *same* entire cubic factorization.
"""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,polynomial_cone,cubic_remainders as cr
NV=7;ZERO=(0,)*NV
signature=cr.signature;reflected=cr.reflected

def const(c):return {ZERO:F(c)} if c else {}
def power(q,n):
    r=const(1)
    for _ in range(n):r=p.mul(r,q)
    return r
def evaluate(c,t):
    q={}
    for x in c[::-1]:q=p.add(p.mul(q,t),x)
    return q

@lru_cache(None)
def model_slow(left_gap,right_gap):
    events=[]
    for i in range(6):
        events.append(('root',i))
        if i==left_gap:events.append(('marker',0))
        if i==right_gap:events.append(('marker',2))
    X=[{tuple(int(i==j) for j in range(NV)):F(1)} for i in range(NV)];coordinates=[{}]
    for x in X:coordinates.append(p.add(coordinates[-1],x))
    roots=[None]*6;markers=[None]*3
    for tag,x in zip(events,coordinates):
        kind,i=tag
        if kind=='root':roots[i]=x
        else:markers[i]=x
    mean=p.scale(p.add(*roots),F(1,6));markers[1]=p.add(p.scale(mean,3),p.scale(markers[0],-1),p.scale(markers[2],-1))
    Q=[const(1)]
    for r in roots:
        out=[{} for _ in range(len(Q)+1)]
        for i,c in enumerate(Q):out[i]=p.add(out[i],p.scale(p.mul(c,r),-1));out[i+1]=p.add(out[i+1],c)
        Q=out
    D=[Q]
    for _ in range(5):D.append(p.derivative(D[-1]))
    ant=[{}]+[p.scale(q,F(1,i+1)) for i,q in enumerate(Q)];heights=[evaluate(ant,r) for r in roots];hm=evaluate(ant,mean);hs=[evaluate(ant,t) for t in markers]
    e2=p.add(*(p.mul(markers[i],markers[j]) for i in range(3) for j in range(i+1,3)),p.scale(D[3][1],F(-1,120)))
    e3=p.add(p.mul(p.mul(markers[0],markers[1]),markers[2]),p.scale(D[3][0],F(1,120)))
    # D3/120 = product(x-markers) - e2*x + e3, checked coefficientwise.
    product=[const(1)]
    for t in markers:
        out=[{} for _ in range(len(product)+1)]
        for i,c in enumerate(product):out[i]=p.add(out[i],p.scale(p.mul(c,t),-1));out[i+1]=p.add(out[i+1],c)
        product=out
    product[0]=p.add(product[0],e3);product[1]=p.add(product[1],p.scale(e2,-1))
    if any(p.scale(a,F(1,120))!=b for a,b in zip(D[3],product)):raise ValueError('Cubic Vieta identity fails')
    E=[p.primitive(e2),p.primitive(e3)];B=[];names=[]
    def append(q,name):B.append(p.primitive(q));names.append(name)
    for i in (0,2,4):
        for j in(1,3,5):
            if abs(i-j)==1:continue
            span=p.add(roots[max(i,j)],p.scale(roots[min(i,j)],-1));append(p.divide(p.add(heights[i],p.scale(heights[j],-1)),power(span,3)),('critical',i,j))
    for j in range(2,6):
        for i,r in enumerate(roots):append(evaluate(D[j],r),('root_sign',j,i))
    for j in range(5):append(evaluate(D[j],mean),('mean_sign',j))
    for i,r in enumerate(roots):append(p.add(mean,p.scale(r,-1)),('mean_position',i));append(p.divide(p.add(hm,p.scale(heights[i],-1)),power(p.add(mean,p.scale(r,-1)),2)),('mean_height',i))
    for idx,t in enumerate(markers):
        for i,r in enumerate(roots):
            append(p.add(t,p.scale(r,-1)),('marker_position',idx,i))
            append(p.divide(p.add(hs[idx],p.scale(heights[i],-1)),power(p.add(t,p.scale(r,-1)),2)),('marker_height',idx,i))
        for j in range(6):
            if j!=3:append(evaluate(D[j],t),('marker_sign',idx,j))
        append(p.add(t,p.scale(mean,-1)),('marker_mean_position',idx))
        append(p.divide(p.add(hs[idx],p.scale(hm,-1)),p.add(t,p.scale(mean,-1))),('marker_mean_height',idx))
    for i in range(2):append(p.add(markers[i+1],p.scale(markers[i],-1)),('marker_order',i))
    for i in range(3):
        for j in range(i+1,3):append(p.divide(p.add(hs[j],p.scale(hs[i],-1)),p.add(markers[j],p.scale(markers[i],-1))),('marker_pair',i,j))
    for j,f in enumerate((ant,*D[:3])):append(cr.remainder(f,D[3])[2],('curvature',j))
    return E,B,names

def model(left_gap,right_gap):
    from .joint_cubic_fast import build
    return build(left_gap,right_gap)

def constraints(key):
    tail,ms,*zs=key;pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(6)];marks=pos[3];mu=pos[5][0]
    intervals=[sum(r<m for r in pos[0])-1 for m in marks];E,B,names=model(intervals[0],intervals[2]);out=[]
    for q,name in zip(B,names):
        kind=name[0];s=1
        if kind=='root_sign':j,i=name[1:];s=(-1)**sum(r>pos[0][i] for r in pos[j])
        elif kind=='mean_sign':s=(-1)**sum(r>mu for r in pos[name[1]])
        elif kind=='mean_position':s=1 if mu>pos[0][name[1]] else -1
        elif kind=='mean_height':
            i=name[1];s=ms
            if (s==1 and i%2==0) or(s==-1 and i%2==1):continue
        elif kind=='marker_position':idx,i=name[1:];s=1 if marks[idx]>pos[0][i] else -1
        elif kind=='marker_height':
            idx,i=name[1:];s=zs[idx]
            if(s==1 and i%2==0) or(s==-1 and i%2==1):continue
        elif kind=='marker_sign':idx,j=name[1:];s=(-1)**sum(r>marks[idx] for r in pos[j])
        elif kind=='marker_mean_position':s=1 if marks[name[1]]>mu else -1
        elif kind=='marker_mean_height':
            idx=name[1]
            if zs[idx]==ms:continue
            s=zs[idx]*(1 if marks[idx]>mu else -1)
        elif kind=='marker_pair':
            i,j=name[1:]
            if zs[i]==zs[j]:continue
            s=zs[j]
        elif kind=='curvature':
            j=name[1];values=zs if j==0 else [(-1)**sum(r>m for r in pos[j-1]) for m in marks]
            if values[0]!=values[2] or values[0]==values[1]:continue
            s=values[0]
        out.append(p.scale(q,s))
    return E,out

def verify(key,cert):polynomial_cone.verify(*constraints(key),NV,cert)
def solve(key,degree=5,seconds=8):
    import numpy as np
    from .scaled_primitive import numerical_roots
    r=numerical_roots(key[0]);t=np.sort(np.roots(np.polyder(np.poly(r),3)).real)
    gaps=np.diff(np.sort(np.r_[r,t[0],t[-1]]));scales=np.sqrt(np.maximum(gaps,1e-15))
    return polynomial_cone.solve(*constraints(key),NV,degree,seconds,scales=scales)
