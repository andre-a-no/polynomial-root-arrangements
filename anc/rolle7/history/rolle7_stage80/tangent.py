"""Polynomial differences modulo a shared reference factor."""
from math import comb,lcm,gcd
from functools import lru_cache,reduce
from fractions import Fraction as Q
from itertools import product
from cells73 import signature

def trim(p):
    while p and not p[-1]:p.pop()
    return p

def divmod_poly(a,b):
    a=list(map(Q,a))
    q=[0]*max(0,len(a)-len(b)+1)
    while len(a)>=len(b):
        k=len(a)-len(b)
        q[k]=a[-1]/b[-1]
        for j,c in enumerate(b):a[k+j]-=c*q[k]
        trim(a)
    return q,a

def derivative(p,d):
    return trim([comb(j,d)*p[j] for j in range(d,len(p))])

def multiply(a,b):
    if not a or not b:return []
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return trim(c)

def subtract(a,b):
    return trim([(a[k] if k<len(a) else 0)-(b[k] if k<len(b) else 0) for k in range(max(len(a),len(b)))])

@lru_cache(None)
def system(i,j,ref,basis):
    a,b=derivative(ref,i),derivative(ref,j)
    p,q=a,b
    while q:p,q=q,divmod_poly(p,q)[1]
    u,r=divmod_poly(a,p)
    v,s=divmod_poly(b,p)
    assert not r and not s
    den=lcm(*(Q(c).denominator for c in u+v))
    u,v=([int(c*den) for c in t] for t in (u,v))
    rows=[subtract(multiply(u,derivative(t,j)),multiply(v,derivative(t,i))) for t in basis]
    return u,rows

def bern(poly,a,b,S):
    if not poly:return (0,0)
    n=len(poly)-1
    t=[(b-a)**j*sum(poly[k]*comb(k,j)*a**(k-j)*S**(n-k) for k in range(j,n+1)) for j in range(n+1)]
    vals=[sum(t[j]*comb(i,j)*(360360//comb(n,j)) for j in range(i+1)) for i in range(n+1)]
    assert all(360360%comb(n,j)==0 for j in range(n+1))
    return min(vals),max(vals)

def bounds(w,l,h,S):
    a,b=w.index('5'),w.rindex('5')
    def key(i,j,k):return (i*28+j)*28+k
    for i,d in enumerate(w):
        mag=(6-int(d))*S
        if i<a:
            q=key(i,a,b)
            lo=-mag if h[q]==S else max(-mag,S-(2*S*S+S-h[q]-1)//(S-h[q]))
            hi=S-2*S*S//(S-l[q])
        elif i>b:
            q=key(a,b,i)
            lo=2*S*S//h[q]-S
            hi=mag if not l[q] else min(mag,(2*S*S+l[q]-1)//l[q]-S)
        elif i==a:lo=hi=-S
        elif i==b:lo=hi=S
        elif d=='6':lo=hi=0
        else:
            q=key(a,i,b)
            lo,hi=2*l[q]-S,2*h[q]-S
        assert lo<=hi
        yield lo,hi

REF=(0,-243,0,135,0,-21,0,1)
BASIS=tuple((0,)*j+(1,) for j in range(5))
def rows_for(w,boxes,S,ref=REF,basis=BASIS):
    result=[]
    for k,(lo,hi) in enumerate(boxes):
        i=int(w[k])
        for j,s in enumerate(signature(w,k)[:7]):
            if not s:continue
            u,polys=system(i,j,ref,basis)
            low,high=bern(u,lo,hi,S)
            if low<=0<=high:continue
            sign=s*(1 if low>0 else -1)
            degree=max(map(len,polys))
            row=[]
            for p in polys:
                x,y=bern(p,lo,hi,S)
                factor=S**(degree-len(p))
                row.append((x*factor,y*factor) if sign>0 else (-y*factor,-x*factor))
            result.append(row)
    return result

def upper(rows,signs):
    return [tuple(hi if s==1 else -lo for (lo,hi),s in zip(row,signs)) for row in rows]

CLUSTER_BASIS=BASIS[:4]+((0,0,0,0,35,0,0,1),)
CLUSTER_REF=(49,0,-63,0,15,0,-1)

def cluster_bounds(w,l,h,S):
    a,b=w.index('4'),w.index('5')
    for i in range(21):
        if i<a:
            q=(i*28+a)*28+b
            if h[q]==S:return
            yield -(S*S+S-h[q]-1)//(S-h[q]),-(S*S//(S-l[q]))
        elif i>b:
            q=(a*28+b)*28+i
            if not l[q]:return
            yield S*S//h[q]-S,(S*S+l[q]-1)//l[q]-S
        elif i==a:yield -S,-S
        elif i==b:yield 0,0
        else:
            q=(a*28+i)*28+b
            yield l[q]-S,h[q]-S

def cluster_rows(w,l,h,S):
    assert w.endswith('6543210')
    boxes=list(cluster_bounds(w,l,h,S))
    assert all(lo<=hi for lo,hi in boxes)
    rows=rows_for(w,boxes,S,CLUSTER_REF,CLUSTER_BASIS)
    rows.append([(0,0)]*4+[(1,1)])
    return rows
