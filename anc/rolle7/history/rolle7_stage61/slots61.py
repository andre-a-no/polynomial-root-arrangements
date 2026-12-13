"""Linear cuts from all possible ranks of a rational point in the full Rolle word."""
from math import prod
from contextlib import contextmanager
import polar61 as polar
import root57 as root

def rows_at(w,l,h,q,t,groups,cap=None):
    vals={1:[0]*33+[t],**{n:root.val(n,t) for n in range(2,8)}}
    bounds={}
    for n,v in vals.items():
        low=q*v[-1];high=low
        for i in range(28,33):
            c=v[i];low+=min(c*l[i],c*h[i]);high+=max(c*l[i],c*h[i])
        bounds[n]=(low,high)
    possible=[]
    for p in range(29):
        if any(l[i]>t for i in range(p)) or any(h[i]<t for i in range(p,28)):continue
        ranges={}
        for n in range(1,8):
            low=high=q;sign=1
            for i in groups[n]:
                if i<p:
                    low*=max(0,t-h[i]);high*=t-l[i]
                else:
                    low*=max(0,l[i]-t);high*=h[i]-t;sign=-sign
            if cap:
                bound=cap(n,q,t,tuple((l[i],h[i]) for i in groups[n]),sum(i<p for i in groups[n]))
                if bound is None:break
                high=min(high,q*bound)
            if sign<0:low,high=-high,-low
            low=max(low,bounds[n][0]);high=min(high,bounds[n][1])
            if low>high:break
            ranges[n]=(low,high)
        else:possible.append((p,ranges))
    if not possible:return [tuple([0]*33+[-1])]
    out=[]
    first=possible[0][0];last=possible[-1][0]
    for i in range(28):
        if i<first and h[i]>t:
            v=[0]*34;v[i]=-q;v[-1]=t;out.append(root.norm(v))
        if i>=last and l[i]<t:
            v=[0]*34;v[i]=q;v[-1]=-t;out.append(root.norm(v))
    for n in range(3,8):
        for sg in (-1,1):
            values=[(p,ran[n][0] if sg>0 else -ran[n][1]) for p,ran in possible]
            floor=min(v for _,v in values)
            v=[sg*q*x for x in vals[n]]
            if floor>(bounds[n][0] if sg>0 else -bounds[n][1]):
                cut=v.copy();cut[-1]-=floor;out.append(root.norm(cut))
            for i in range(first,last):
                if not l[i]<t<h[i]:continue
                # x_i <= t when rank p exceeds i and x_i >= t otherwise.
                a=min(y for p,y in values if p>i);b=min(y for p,y in values if p<=i)
                if a==b:continue
                x,y=(t,h[i]) if a<b else (l[i],t)
                cut=[(y-x)*c for c in v];cut[i]-=(b-a)*q;cut[-1]+=(b-a)*x-(y-x)*a
                out.append(root.norm(cut))
    return out

def constraints(w,l,h,q,cap=None):
    groups={n:root.roots(w,n) for n in range(1,8)}
    ts={0,-q,q,*(s*q//2 for s in (-5,-3,-1,1,3,5))}
    for n in (3,4,5):
        for i in groups[n]:
            ts.add((l[i]+h[i])//2)
            if n==3:ts.update((l[i],h[i]))
    return [r for t in sorted(ts) for r in rows_at(w,l,h,q,t,groups,cap)]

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
