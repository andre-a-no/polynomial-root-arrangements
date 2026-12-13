"""Centered power sums at every marker, using certified intervals on successive distances."""
from functools import lru_cache
from contextlib import contextmanager
import numpy as np
import root57 as rt,marked57 as md,rank62,moments60
from grid60 import grid
@lru_cache(maxsize=60000)
def envelope(a,b,p,style):
    # For u in [a,b] return (s,t) with s*u+t below and above u^p.
    if p%2 and a<0<b:
        sl=p*((a+b)//2)**(p-1)
        vals=[p*a**(p-j)*b**j-sl*((p-j)*a+j*b) for j in range(p+1)]
        return (sl,min(vals)//p),(sl,-((-max(vals))//p))
    if b<=0:
        if a==b==0:return (0,0),(0,0)
        low,high=envelope(-b,-a,p,style);sg=(-1)**p
        if sg<0:low,high=high,low
        return (-sg*low[0],sg*low[1]),(-sg*high[0],sg*high[1])
    # Even powers are convex on the complete real line.
    t=(a+b)//2 if style==0 else a if style==1 else b
    low=(p*t**(p-1),-(p-1)*t**p)
    slope=sum(a**j*b**(p-1-j) for j in range(p))
    return low,(slope,a**p-slope*a)
def distances(w,l,h):
    lo=np.asarray(l[:28],dtype=np.int32);hi=np.asarray(h[:28],dtype=np.int32)
    d=np.ascontiguousarray(hi[None,:]-lo[:,None])
    rr,cc=np.tril_indices(28);d[rr,cc]=np.minimum(d[rr,cc],0);np.fill_diagonal(d,0)
    if rank62.propagate(w,d,3):return d
def rows(w,l,h,q,dist):
    if dist is None:return [(0,)*33+(-1,)]
    ds=dist.tolist();answer=[]
    for n in range(2,8):
        xs=rt.roots(w,n);p2=q*q*n*(n-1)
        p3=moments60.power_sum(n,3)
        for y in range(len(w)):
            for power in (2,3):
                # sum (Y-X)^2 = n Y^2 + P2; sum (Y-X)^3 = n Y^3+3P2 Y-P3
                for style in (0,):
                    lower=[0]*34;upper=[0]*34
                    for x in xs:
                        if x==y:continue
                        lo,hi=envelope(-ds[y][x],ds[x][y],power,style)
                        for row,(s,t) in ((lower,lo),(upper,hi)):
                            row[y]+=s*q;row[x]-=s*q;row[-1]+=t
                    lo,hi=envelope(l[y],h[y],power,style)
                    for sg,total,bound in ((1,upper,lo),(-1,lower,hi)):
                        s,t=bound;total[y]-=n*q*s;total[-1]-=n*t
                        if power==2:total[-1]-=p2
                        else:
                            total[y]-=3*p2*q
                            for j,v in enumerate(p3):
                                if v:total[j]+=v
                        answer.append(rt.norm(total if sg==1 else [-x for x in total]))
    return answer
@contextmanager
def enhanced(q):
    with rank62.enhanced(q):
        old=md.model57
        def model(w,l,h,use):
            base=old(w,l,h,use)
            return rt.Data(w,base.rows+rows(w,l,h,q,distances(w,l,h)))
        md.model57=model
        try:yield
        finally:md.model57=old
def search(w,q=1024,depth=5,rounds=6,sub=3):
    with enhanced(q):
        t=md.run(w,depth,rounds,sub)
        if t:return [q,t]
def replay(w,p):
    with enhanced(p[0]):return md.replay(w,p[1])
