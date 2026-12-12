"""Sharp group-sum bounds from the fixed mean and variance, followed by bounded AM–GM."""
from math import isqrt,prod
from functools import lru_cache
from contextlib import contextmanager
import slots61,polar61 as polar,root57 as root

K=1<<12
def fill(brackets,total):
    if not brackets:return 1
    lo=[K*x for x,y in brackets];hi=[K*y for x,y in brackets]
    if sum(lo)>total:return None
    if sum(hi)<=total:return prod(hi)
    a=min(lo);b=max(hi)
    while a<b:
        m=(a+b)//2
        if sum(max(x,min(m,y)) for x,y in zip(lo,hi))>=total:b=m
        else:a=m+1
    return prod(max(x,min(a,y)) for x,y in zip(lo,hi))

@lru_cache(maxsize=60000)
def cap(n,q,t,box,p):
    k=n-p
    left=[(max(0,t-b),t-a) for a,b in box[:p]]
    right=[(max(0,a-t),b-t) for a,b in box[p:]]
    if any(a>b for a,b in left+right):return None
    squared=(K*q)**2*(n-1)*p*k
    s=isqrt(squared);s+=s*s<squared
    ml=min(p*t*K+s,K*sum(b for a,b in left))
    mr=min(-k*t*K+s,K*sum(b for a,b in right))
    ml=min(ml,mr+n*t*K);mr=min(mr,ml-n*t*K)
    if ml<0 or mr<0:return None
    a=fill(left,ml);b=fill(right,mr)
    if a is None or b is None:return None
    return (a*b+K**n-1)//K**n

def constraints(w,l,h,q):return slots61.constraints(w,l,h,q,cap)
@contextmanager
def enhanced():
    original=polar.model
    def model(w,l,h,q,use):
        return root.Data(w,original(w,l,h,q,use).rows+constraints(w,l,h,q))
    polar.model=model
    try:yield
    finally:polar.model=original

def search(w,q=1024,depth=5,rounds=6,sub=4):
    with enhanced():return polar.search(w,q,depth,rounds,sub)
def replay(w,p):
    with enhanced():return polar.replay(w,p)
