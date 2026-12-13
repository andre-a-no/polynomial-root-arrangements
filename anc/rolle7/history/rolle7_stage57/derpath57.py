"""Perturbation in a direction that is a stationary derivative of the initial polynomial."""
from collections import deque
from functools import lru_cache

@lru_cache(maxsize=60000)
def edges(w,m,g):
    k=7-m
    derivs=[(-1)**w[i+1:].count(str(int(d)+1)) for i,d in enumerate(w)]
    signs=[(-1)**w[i+1:].count(str(int(d)+m)) for i,d in enumerate(w)]
    v=[-g*s*h if int(d)<=k else 0 for s,h,d in zip(derivs,signs,w)]
    end=any(w[i:i+3]=='010' and g*signs[i]*(-1)**w[i+2:].count('2')>0 for i in range(len(w)-2))
    out=[]
    for i,(l,r) in enumerate(zip(w,w[1:])):
        gap=abs(int(l)-int(r))
        if gap in (0,1,m):continue
        if v[i]>v[i+1] or v[i]==v[i+1]!=0:out.append(w[:i]+r+l+w[i+2:])
    return end,out

def reach(w,m,g,known,full):
    queue=deque([w]);seen={w}
    while queue:
        s=queue.popleft();end,neighbors=edges(s,m,g)
        if end:return 0
        for z in neighbors:
            if z in known:return 0
            if z in full and z not in seen:seen.add(z);queue.append(z)
    return len(seen)
