"""Sharp chord and tangent bounds on the normalized cubic, plus centered sphere supports."""
from contextlib import contextmanager
from math import isqrt
from functools import lru_cache
import root57 as rt,marked57 as md,rank62
def ceilroot(a):
    s=isqrt(a);return s+(s*s<a)
@lru_cache(maxsize=16384)
def cubic(q,a,b):
    if not -q<=a<=b<=q:raise ValueError('invalid normalized middle-root interval')
    # W=q*(gamma-alpha), m=q*middle. W^2+3m^2=12q^2.
    unit=1<<18
    def low(t):return isqrt((12*q*q-3*t*t)*unit*unit)
    planes=[];la,lb=low(a),low(b)
    if a==b:planes.append((0,unit,-la))
    else:planes.append((-(lb-la),(b-a)*unit,b* -la+a*lb))
    for t in {a,(3*a+b)//4,(a+b)//2,(a+3*b)//4,b}:
        # W is positive. Replacing the positive normal component by a lower bound is safe.
        planes.append((-3*t*unit,-low(t),12*q*q*unit))
    return planes
def rows(w,l,h,q):
    out=[]
    xs=rt.roots(w,3);low,mid,high=xs
    a=max(l[mid],-q);b=min(h[mid],q)
    if a>b:return [(0,)*33+(-1,)]
    for cm,cw,c in cubic(q,a,b):
        r=[0]*34;r[mid]=q*cm;r[low]=-q*cw;r[high]=q*cw;r[-1]=c;out.append(rt.norm(r))
    for n in range(3,8):
        xs=rt.roots(w,n);lo=[l[i] for i in xs];hi=[h[i] for i in xs]
        mid=[(a+b)//2 for a,b in zip(lo,hi)]
        dirs=[mid,lo,hi]
        for j in range(1,n):dirs.extend([lo[:j]+hi[j:],hi[:j]+lo[j:]])
        for i in range(n):
            for v in (lo[i],hi[i]):
                d=mid.copy();d[i]=v;dirs.append(d)
        for d in dirs:
            sq=n*sum(a*a for a in d)-sum(d)**2
            if sq==0:continue
            r=[0]*34
            for i,c in zip(xs,d):r[i]=-q*c
            r[-1]=ceilroot(q*q*(n-1)*sq);out.append(rt.norm(r))
    return out
@contextmanager
def enhanced(q):
    with rank62.enhanced(q):
        old=md.model57
        def model(w,l,h,use):return rt.Data(w,old(w,l,h,use).rows+rows(w,l,h,q))
        md.model57=model
        try:yield
        finally:md.model57=old
def search(w,q=1024,depth=6,rounds=6,sub=3):
    with enhanced(q):
        t=md.run(w,depth,rounds,sub)
        if t:return [q,t]
def replay(w,p):
    with enhanced(p[0]):return md.replay(w,p[1])
