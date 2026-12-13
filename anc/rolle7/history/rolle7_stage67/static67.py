"""Directed deformations whose defining reference points are stationary derivative roots."""
from bisect import bisect_left
from collections import deque
from functools import lru_cache
from math import comb,factorial
from jetcheck59 import check_signs
from direction63 import one_sign
from check59 import info,par
@lru_cache(maxsize=40000)
def shape(spec,sg):
    assert sg in (1,-1);kind,*values=spec
    if kind=='jet':
        k=len(values);assert 1<=k<=3 and all(1<=abs(j)<=6 for j in values)
        used=sorted(set(abs(v) for v in values))
        compressed=tuple((1 if v>0 else -1)*(1+used.index(abs(v))) for v in values)
        sectors,pins=check_signs(compressed)
        A=[sectors[bisect_left(used,i+1)] for i in range(7)]
        B=[pins[used.index(i)] if i in used else sectors[bisect_left(used,i)] for i in range(1,7)]
        # Select all roots of the stationary cubic, quadratic and linear derivatives.
        group=4
    else:
        assert kind=='fixed' and 1<=len(values)-1<=4 and values[-1]>0
        k=len(values)-1;group=5;anchors=(-1,0,1);A=[[] for _ in range(4)];B=[[] for _ in range(3)]
        for d in range(7):
            a=[comb(j,d)*values[j] for j in range(d,k+1)]
            for j,u in enumerate(anchors):
                x=sum(t*u**i for i,t in enumerate(a));s=(x>0)-(x<0);B[j].append((s,s))
            for j in range(4):
                if not a:A[j].append((0,0));continue
                n=len(a)-1;u=anchors[0] if j==0 else anchors[j-1];delta=-1 if j==0 else 1
                shift=[delta**t*sum(comb(i,t)*a[i]*u**(i-t) for i in range(t,n+1)) for t in range(n+1)]
                if j in (1,2):shift=[sum(shift[i]*comb(n-i,h-i) for i in range(h+1)) for h in range(n+1)]
                s=one_sign([v*(factorial(n)//comb(n,i)) for i,v in enumerate(shift)])
                A[j].append((s,s) if s else (-1,1))
    def conv(layer):return tuple(tuple(sorted(-sg*x for x in pair)) for pair in layer)
    return k,group,tuple(map(conv,A)),tuple(map(conv,B))
def moves(w,origin,k,group,A,B):
    fixed=[i for i,v in enumerate(w) if int(v)>=group];orig=[i for i,v in enumerate(origin) if int(v)>=group]
    assert len(fixed)==len(B) and [w[i] for i in fixed]==[origin[i] for i in orig]
    digits=list(map(int,w));_,ct=info(w);_,start=info(origin)
    def den(i,d):return par(6-d-ct[i][d+1]) if d<6 else 1
    for i in range(26):
        if w[i:i+3]=='010':
            v=A[bisect_left(fixed,i)][0]
            if any(-t*par(5-ct[i][2])>0 for t in v):return True,[]
    neighbors=[]
    for i,(d,e) in enumerate(zip(digits,digits[1:])):
        if abs(d-e)<2 or min(d,e)>k:continue
        pin=i if d>=group else i+1 if e>=group else -1
        if pin>=0:
            j=bisect_left(fixed,pin);m=2*i+1-pin;dm=digits[m];v=par(7-dm-start[orig[j]][dm])
            if ct[pin][dm]!=start[orig[j]][dm] or v not in B[j][dm] or (1 if pin>i else -1)*v*den(m,dm)<=0:continue
        else:
            layer=A[bisect_left(fixed,i)]
            left=[t*den(i,d) for t in layer[d]];right=[t*den(i+1,e) for t in layer[e]]
            if not any(x>y or x==y!=0 for x in left for y in right):continue
        neighbors.append(w[:i]+w[i+1]+w[i]+w[i+2:])
    return False,neighbors
def replay(w,p,known,full):
    typ,spec,sg=p;assert typ=='static67';k,g,A,B=shape(tuple(spec),sg)
    queue=deque([w]);seen={w}
    while queue:
        s=queue.popleft();end,nb=moves(s,w,k,g,A,B)
        if end:return 0
        for v in nb:
            if v in known:return 0
            if v in full and v not in seen:seen.add(v);queue.append(v)
    return len(seen)
