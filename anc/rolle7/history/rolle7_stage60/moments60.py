"""Linear enclosures of the first five Newton sums on all derivative layers."""
from base60 import *
import marked57 as previous
from root57 import Q, B, NV, Data, norm, roots, initial
from math import comb
from functools import lru_cache
from contextlib import contextmanager

@lru_cache(maxsize=20000)
def envelope(l,h,t,k,style):
    # y=Q*x-t, f(y)=y**k. Enclose f by two parallel affine functions on [a,b].
    a,b=l-t,h-t
    slope=k*([a,(a+b)//2,b,a][style])**(k-1) if style!=3 or a==b else (b**k-a**k)//(b-a)
    # Bernstein coefficients on [a,b] of k*(y**k-slope*(y+t)).
    cuts=[k*(a**(k-j)*b**j)-slope*((k-j)*l+j*h) for j in range(k+1)]
    return k*Q*slope,min(cuts),max(cuts)

@lru_cache(None)
def power_sum(n,j):
    # Sum of (Q*x)^j over roots of the normalized, monic degree-n derivative.
    v=[0]*(NV+1)
    def C(r):return comb(n,r) if r<=n else 0
    if j==0:v[-1]=n
    if j==2:v[-1]=2*C(2)*Q**2
    if j==3:v[28]=-3*C(3)*B[0]*Q**3
    if j==4:v[-1]=2*C(2)**2*Q**4;v[29]=-4*C(4)*B[1]*Q**4
    if j==5:v[28]=-5*C(2)*C(3)*B[0]*Q**5;v[30]=-5*C(5)*B[2]*Q**5
    return tuple(v)

@lru_cache(None)
def shifted(n,k,t):
    weights=[k*comb(k,j)*(-t)**(k-j) for j in range(k+1)]
    return tuple(sum(a*b for a,b in zip(weights,col)) for col in zip(*(power_sum(n,j) for j in range(k+1))))

def constraints(w,l,h):
    rows=[]
    for n in range(3,8):
        ix=roots(w,n)
        for k in range(2,6):
            for t in ((0,) if k==2 else (-Q,0,Q)):
                exact=shifted(n,k,t)
                for style in (0,1,2,3):
                    r=list(exact);low=high=0
                    for i in ix:
                        slope,a,b=envelope(l[i],h[i],t,k,style);r[i]-=slope;low+=a;high+=b
                    s=[-v for v in r];s[-1]+=high;r[-1]-=low;rows.extend((norm(r),norm(s)))
    return rows

@contextmanager
def enhanced():
    original=previous.model57
    def model(w,l,h,use):
        return Data(w,original(w,l,h,use).rows+constraints(w,l,h))
    previous.model57=model
    try:yield
    finally:previous.model57=original

def run(w,depth=2):
    with enhanced():return previous.run(w,depth,5,3)
def verify(w,p):
    with enhanced():return previous.replay(w,p)
