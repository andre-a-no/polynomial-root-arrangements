"""Common Bernstein controls for all coefficients of a comparison row."""
from itertools import product
from math import comb, factorial
from tangent import system,bounds,cluster_bounds,signature,bern,BASIS,CLUSTER_BASIS,REF,CLUSTER_REF
from functools import lru_cache

TRIPLE=(0,-343,0,147,0,-21,0,1)
SIX=(125,0,-75,0,15,0,-1)

def controls(poly,a,b,S,n):
    t=[(b-a)**j*sum(poly[k]*comb(k,j)*a**(k-j)*S**(n-k) for k in range(j,len(poly))) for j in range(len(poly))]
    return [sum(t[j]*comb(i,j)*(factorial(n)//comb(n,j)) for j in range(min(i+1,len(t)))) for i in range(n+1)]

def offset(key):
    i,j,k=key
    assert 0<=i<j<k<28
    return (i*28+j)*28+k

def centered(w,l,h,S,a,b,begin,end):
    for i in range(begin,end):
        if i<a:
            q=offset((i,a,b))
            if h[q]==S:yield None;continue
            yield -(S*S+S-h[q]-1)//(S-h[q]),-(S*S//(S-l[q]))
        elif i>b:
            q=offset((a,b,i))
            if not l[q]:yield None;continue
            yield S*S//h[q]-S,(S*S+l[q]-1)//l[q]-S
        elif i==a:yield -S,-S
        elif i==b:yield 0,0
        else:
            q=offset((a,i,b))
            yield l[q]-S,h[q]-S

def middle(w,l,h,S,a,b):
    for interval in centered(w,l,h,S,a,b,0,28):
        if interval is None:yield None
        else:yield tuple(2*v+S for v in interval)

from tangent import derivative
def jet(poly,k,x):
    return sum(c*x**j for j,c in enumerate(derivative(poly,k)))

def rows(w,l,h,S,mode):
    if mode in ('balanced','paired'):
        a,b,c=[i for i,d in enumerate(w) if d=='4']
        boxes=middle(w,l,h,S,a,b)
        basis=BASIS[:4]+((0,0,0,0,0,-7,0,1),)
        ref=SIX if mode=='balanced' else CLUSTER_REF
    elif mode=='five':
        a=[i for i,d in enumerate(w) if d=='3'][1]
        b=[i for i,d in enumerate(w) if d=='4'][1]
        assert a<b and w.index('5')<b<w.rindex('5') and b<w.index('6')
        boxes=centered(w,l,h,S,a,b,0,28)
        ref=(0,-25,0,10,0,-1)
        basis=BASIS[:3]+((0,0,0,20,0,0,1),(0,0,0,-35,0,0,0,1))
    elif mode in ('six','cluster'):
        assert w.index('4')<w.index('5')<w.index('6')
        boxes=cluster_bounds(w,l,h,S)
        ref=SIX if mode=='six' else CLUSTER_REF
        basis=CLUSTER_BASIS
    else:
        assert mode in ('triple','center')
        ref=TRIPLE if mode=='triple' else REF
        boxes=bounds(w,l,h,S)
        basis=BASIS
    if mode=='five':
        fixed=((3,-1),(4,0),(5,0))
        values=(0,0,-1)
    elif mode in ('six','cluster'):
        fixed=((4,-1),(5,0),(6,0))
        values=(0,0,-1)
    elif mode in ('balanced','paired'):
        fixed=((4,-1),(4,1),(6,0))
        values=(0,0,-1)
    else:
        fixed=((5,0),(6,0),(7,0))
        values=(-21,0,1)
    assert len(basis)==5 and len({len(t) for t in basis})==5
    assert all(t[-1]>0 for t in basis)
    assert tuple(jet(ref,k,x) for k,x in fixed)==values
    assert all(jet(p,k,x)==0 for k,x in fixed for p in basis)
    answer=[]
    for k,box in enumerate(boxes):
        if box is None:continue
        a,b=box
        assert a<=b
        i=int(w[k])
        if i>=len(ref):continue
        for j,s in enumerate(signature(w,k)[:min(7,len(ref))]):
            if not s:continue
            u,terms=system(i,j,ref,basis)
            x,y=bern(u,a,b,S)
            if x<=0<=y:continue
            factor=s if x>0 else -s
            degree=max(map(len,terms))-1
            assert degree>=0
            points=list(zip(*(controls(poly,a,b,S,degree) for poly in terms)))
            answer.append([tuple(factor*v for v in point) for point in points])
    if basis==CLUSTER_BASIS or mode in ('balanced','paired'):
        answer.append([(0,0,0,0,1)])
    if mode=='five':
        answer.extend([[(0,0,0,-1,0)],[(0,0,0,0,1)]])
    return answer

def extended(w,l,h,S,mode):
    result=rows(w,l,h,S,mode)
    if mode=='five':
        a=[i for i,d in enumerate(w) if d=='3'][1]
        b=[i for i,d in enumerate(w) if d=='4'][1]
        c=w.index('6')
        q=offset((a,b,c))
        p=S-h[q]
        result.append([(0,0,0,-h[q],-7*p+1)])
        result.append([(0,0,0,l[q],7*(S-l[q])+1)])
    return result

def row6(w,l,h,S,mode):
    if mode=='full6':
        a,b,c=[i for i,d in enumerate(w) if d=='4']
        boxes=list(middle(w,l,h,S,a,b))
        assert b<w.index('6')
        basis=BASIS[:4]+((0,0,0,0,0,-7,0,1),SIX)
        answer=[[v+(0,) for v in r] for r in extended(w,l,h,S,'balanced')]+[[(0,0,0,0,0,1)]]
        q=offset((a,b,w.index('6')))
        # t=2/(1+1/(7*lambda))=14lambda/(7lambda+1)
        answer.extend([[(0,0,0,0,14*S-7*l[q],1-l[q])],[(0,0,0,0,-14*S+7*h[q],h[q]+1)]])
    else:
        refmode=mode[4:]
        answer=[[v+(0,) for v in r] for r in extended(w,l,h,S,refmode)]+[[(0,0,0,0,0,1)]]
        if refmode=='five':
            a=[i for i,d in enumerate(w) if d=='3'][1]
            b=[i for i,d in enumerate(w) if d=='4'][1]
            boxes=list(centered(w,l,h,S,a,b,0,28))
            basis=BASIS[:3]+((0,0,0,20,0,0,1),(0,0,0,-35,0,0,0,1),(0,-25,0,10,0,-1))
        else:
            assert refmode=='paired'
            a,b,c=[i for i,d in enumerate(w) if d=='4']
            boxes=list(middle(w,l,h,S,a,b))
            basis=BASIS[:4]+((0,0,0,0,0,-7,0,1),CLUSTER_REF)
    for i,interval in enumerate(boxes):
        if not interval:continue
        L,H=interval
        k=int(w[i])
        if L==H:continue
        polys=[derivative(p,k) for p in basis]
        pts=list(zip(*(controls(poly,L-1,H+1,S,7-k) for poly in polys)))
        for s in (-1,1):
            answer.append([tuple(s*v for v in p) for p in pts])
    for k in range(7):
        tangents=[derivative(p,k) for p in basis]
        indices=[i for i,d in enumerate(w) if int(d)==k]
        for j in range(len(indices)+1):
            p=indices[j-1] if j else None
            q=indices[j] if j<len(indices) else None
            if (p is not None and not boxes[p]) or (q is not None and not boxes[q]):continue
            ll=boxes[p][1] if p is not None else -7*S
            hh=boxes[q][0] if q is not None else 7*S
            if ll+2>hh:continue
            for y in (ll+1,hh-1,(ll+hh)//2):
                sign=(-1)**(len(indices)-j)
                answer.append([tuple(sign*sum(a*y**m*S**(7-k-m) for m,a in enumerate(poly)) for poly in tangents)])
    return answer
