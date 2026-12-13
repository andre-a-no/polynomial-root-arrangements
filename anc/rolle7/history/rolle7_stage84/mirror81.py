"""Symmetric-part comparisons of two roots of the same derivative."""
from controls80 import controls,jet
from tangent import derivative,bounds,signature,BASIS
from math import comb
from itertools import product

def times(u,v):
    a,b=u;c,d=v
    w=(a*c,a*d,b*c,b*d)
    return min(w),max(w)

def ranges(boxes,w,k,A,B,S):
    t=(k+1)*comb(7,k+1)
    r=t,t
    for i,d in enumerate(w):
        if int(d)==k+1:
            a,b=boxes[i];r=times(r,(A-b,B-a))
    return r[0]*S**k,r[1]*S**k

def mirror(w,l,h,S,mode):
    if isinstance(mode,(tuple,list)):return anchored(w,l,h,S,mode)
    if mode=='mirror6':return local(w,l,h,S,mode)
    assert mode=='mirror'
    boxes=list(bounds(w,l,h,S))
    basis=BASIS[::2]
    result=[]
    for i in range(7):
        pos=[r for r,d in enumerate(w) if int(d)==i]
        for x,z in zip(pos,pos[::-1]):
            u,v=boxes[x];a,b=boxes[z];a,b=-b,-a
            A,B=min(a,u),max(b,v)
            if A>B:continue
            R=ranges(boxes,w,i,A,B,S)
            if R[0]<=0<=R[1]:continue
            for j in range(7):
                s=signature(w,x)[j]
                if not s or s!=(-1)**j*signature(w,z)[j]:continue
                T=ranges(boxes,w,j,A,B,S)
                f=s if R[0]>0 else -s
                n=max(0,4-min(i,j))
                di=[controls(derivative(p,i),a,b,S,n) for p in basis]
                dj=[controls(derivative(p,j),a,b,S,n) for p in basis]
                out=[]
                for c,d in product(R,T):
                    for k in range(n+1):
                        out.append(tuple(f*(c*dj[r][k]-d*di[r][k]) for r in range(3)))
                result.append(list(dict.fromkeys(out)))
    return result

from controls80 import middle,offset
def local_range(boxes,w,k,A,B,S,L):
    # L contains 7 S times the leading coefficient.
    m=6-k
    t=(k+1)*comb(7,k+1)
    if not m:return t*L[0]*S**6,t*L[1]*S**6
    pos=[r for r,d in enumerate(w) if int(d)==k+1]
    assert len(pos)==m
    X,Y=A,B
    p=(t,t)
    for r in pos[:-1]:
        if boxes[r] is None:return
        a,b=boxes[r];X+=a;Y+=b
        p=times(p,(A-b,B-a))
    u,v=times(L,(X,Y))
    p=times(p,(u-m*S*S,v-m*S*S))
    return p[0]*S**k,p[1]*S**k

def local(w,l,h,S,mode):
    assert mode=='mirror6'
    a,b,c=[i for i,d in enumerate(w) if d=='4']
    boxes=list(middle(w,l,h,S,a,b))
    q=offset((a,b,c))
    L=(3*S*l[q]//(2*S-l[q]),(3*S*h[q]+2*S-h[q]-1)//(2*S-h[q]))
    basis=(BASIS[1],BASIS[3],(0,0,0,0,0,-7,0,1))
    result=[[(0,0,1)]]
    for i in range(6):
        pos=[r for r,d in enumerate(w) if int(d)==i][:-1]
        for x,z in zip(pos,pos[::-1]):
            if boxes[x] is None or boxes[z] is None:continue
            u,v=boxes[x];a,b=boxes[z];a,b=-b,-a
            A,B=min(a,u),max(b,v)
            R=local_range(boxes,w,i,A,B,S,L)
            if R is None or R[0]<=0<=R[1]:continue
            for j in range(7):
                s=signature(w,x)[j]
                if not s or s!=-(-1)**j*signature(w,z)[j]:continue
                T=local_range(boxes,w,j,A,B,S,L)
                if T is None:continue
                f=s if R[0]>0 else -s
                n=7-min(i,j)
                di=[controls(derivative(p,i),a,b,S,n) for p in basis]
                dj=[controls(derivative(p,j),a,b,S,n) for p in basis]
                out=[]
                for c,d in product(R,T):
                    for k in range(n+1):
                        out.append(tuple(f*(c*dj[r][k]-d*di[r][k]) for r in range(3)))
                result.append(list(dict.fromkeys(out)))
    return result

from functools import lru_cache
@lru_cache(None)
def symmetric_basis(parity,k):
    js=list(range(parity,8,2))
    elim=min(j for j in js if j>=k)
    basis=[]
    for j in js:
        if j==elim:continue
        p=[0]*(j+1);p[j]=comb(elim,k)
        if j>=k:p[elim]=-comb(j,k)
        assert jet(p,k,1)==jet(p,k,-1)==0
        basis.append(tuple(p))
    return basis
def anchored(w,l,h,S,mode):
    name,d,g,a,b=mode
    assert name=='anchored' and d in (0,1) and 0<=g<=5 and 0<=a<b<28
    assert int(w[a])==int(w[b])==g
    basis=symmetric_basis(d,g)
    boxes=list(middle(w,l,h,S,a,b))
    result=[]
    if d:
        assert b<w.index('6')
        q=offset((a,b,w.index('6')))
        L=S*l[q]//(2*S-l[q]),(S*h[q]+2*S-h[q]-1)//(2*S-h[q])
        result.append([(0,0,1)])
    elif any(x is None for x in boxes):return []
    for i in range(7-d):
        pos=[r for r,c in enumerate(w) if int(c)==i]
        if d:pos=pos[:-1]
        for x,z in zip(pos,pos[::-1]):
            if boxes[x] is None or boxes[z] is None:continue
            u,v=boxes[x];r,t=boxes[z];r,t=-t,-r
            A,B=min(r,u),max(t,v)
            R=local_range(boxes,w,i,A,B,S,L) if d else ranges(boxes,w,i,A,B,S)
            if R is None or R[0]<=0<=R[1]:continue
            for j in range(7):
                s=signature(w,x)[j]
                if not s or s!=(-1)**(j+d)*signature(w,z)[j]:continue
                T=local_range(boxes,w,j,A,B,S,L) if d else ranges(boxes,w,j,A,B,S)
                if T is None:continue
                f=s if R[0]>0 else -s
                n=6+d-min(i,j)
                di=[controls(derivative(p,i),r,t,S,n) for p in basis]
                dj=[controls(derivative(p,j),r,t,S,n) for p in basis]
                out=[]
                for c,e in product(R,T):
                    for k in range(n+1):
                        out.append(tuple(f*(c*dj[m][k]-e*di[m][k]) for m in range(3)))
                result.append(list(dict.fromkeys(out)))
    return result
