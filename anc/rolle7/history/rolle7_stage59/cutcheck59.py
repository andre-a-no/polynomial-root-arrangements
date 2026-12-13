"""Exact verification of local velocity bounds with integer extreme rays."""
from functools import lru_cache
from math import comb
from graphcheck58 import info,par
from shapes58 import polynomials

@lru_cache(1)
def rays():
    out=[]
    for z in [(1,),*polynomials()]:
        a=tuple(z)+(0,)*(8-len(z))
        b=tuple(sum(comb(j,h)*a[j] for j in range(h,8)) for h in range(8))
        for sign in [1,-1]:
            v=tuple(sign*t for t in a+b)
            p=sum(1<<j for j,t in enumerate(v) if t>0)
            n=sum(1<<j for j,t in enumerate(v) if t<0)
            out.append((p,n,v))
    return out

@lru_cache(6000)
def cone(signs):
    p=sum(1<<i for i,t in enumerate(signs) if t==1)
    n=sum(1<<i for i,t in enumerate(signs) if t==-1)
    return [v for a,b,v in rays() if a&~p==0 and b&~n==0]

@lru_cache(30000)
def cert(w,i,r,mark,direction=1):
    assert direction in (-1,1)
    at,ct=info(w);d,e=map(int,w[i:i+2]);assert d and e and abs(d-e)>=2
    j=at[0][r] if r>=0 else mark
    assert 0<=j<28 and j not in (i,i+1)
    side=1 if j>i else -1
    def signs(t,zero):
        return tuple(0 if h in zero else (par(7-h-ct[t][h]) if h<7 else 1)*side**h for h in range(8))
    sign=signs(i,(d,e))+signs(j,(int(w[j]),))
    row=cone(sign)
    if any(v and not any(a[h] for a in row) for h,v in enumerate(sign)):return True
    D=sign[d+1];E=sign[e+1]
    if r<0:
        data=[(-(8-d)*a[d-1]*D,(d+1)*a[d+1]*D,-(8-e)*a[e-1]*E,(e+1)*a[e+1]*E) for a in row]
        assert all(min(a)>=0 for a in data)
    else:
        data=[(-sum(a[:d+1])*D,(d+1)*a[d+1]*D,-sum(a[:e+1])*E,(e+1)*a[e+1]*E) for a in row]
    def bilinear(x,y):
        return direction*(x[0]*y[3]+y[0]*x[3]-x[1]*y[2]-y[1]*x[2])
    diag=[bilinear(x,x) for x in data]
    if max(diag,default=0)>0:return False
    for p,x in enumerate(data):
        for q in range(p):
            mixed=bilinear(x,data[q])
            if mixed>0 and (r>=0 or mixed*mixed>diag[p]*diag[q]):return False
    return True
