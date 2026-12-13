"""Affine envelopes for the logarithms of distances in derivative product identities."""
from contextlib import contextmanager
from functools import lru_cache
import numpy as np
import root57,rank62,marked57

C=1<<23
def ceildiv(a,b):return -((-a)//b)

def mantissa(a,b):
    # Enclose 2*atanh(a/b), 0<=a/b<=1/3, in integer units of 1/C.
    assert 0<=3*a<=b
    lo=C*a//b;hi=ceildiv(C*a,b)
    total_l=total_h=0
    for j in range(12):
        total_l+=2*lo//(2*j+1)
        total_h+=ceildiv(2*hi,2*j+1)
        lo=lo*a*a//(b*b)
        hi=ceildiv(hi*a*a,b*b)
    return total_l,total_h+1

LN2=mantissa(1,3)
@lru_cache(maxsize=65536)
def logarithm(x):
    assert isinstance(x,int) and x>0
    k=x.bit_length()-1;unit=1<<k
    l,h=mantissa(x-unit,x+unit)
    return l+k*LN2[0],h+k*LN2[1]

@lru_cache(maxsize=120000)
def line(l,h,upper,choice):
    assert 0<=l<=h and h>0
    if l==h:return (0,logarithm(h)[int(upper)])
    if not upper:
        if l==0:return None
        a=logarithm(l)[0];b=logarithm(h)[0]
        m=(b-a)//(h-l)
        return m,a-m*l
    t=max(1,(l+h)//2 if choice==0 else (3*l+h)//4 if choice==1 else (l+3*h)//4)
    m=C//t
    return m,logarithm(t)[1]-m*t+ceildiv((C-m*t)*(h-t),t)

def distances(w,l,h):
    lo=np.array(l[:28],np.int32);hi=np.array(h[:28],np.int32)
    d=np.ascontiguousarray(hi[None,:]-lo[:,None])
    rr,cc=np.tril_indices(28);d[rr,cc]=np.minimum(d[rr,cc],0);np.fill_diagonal(d,0)
    return d.tolist() if rank62.propagate(w,d,3) else None

@lru_cache(1024)
def relations(w):
    result=[]
    for n in range(2,8):
        orig=root57.roots(w,n);child=root57.roots(w,n-1)
        for i in orig:
            a=tuple(j for j in orig if j!=i);b=tuple(child)
            result.extend(((i,a,b,n,1),(i,b,a,1,n)))
        for i in range(28):
            if i in orig or i in child:continue
            plus=(sum(j>i for j in child)-sum(j>i for j in orig))%2==0
            same=[j for j in orig if (j<i)==plus]
            assert same
            near=min(same,key=lambda j:abs(j-i))
            a=tuple(j for j in orig if j!=near);b=tuple(child)
            result.append((i,a,b,n,-len(same)))
            if len(same)==n:result.append((i,b,a,1,n))
    return result

def rows(w,l,h,q):
    d=distances(w,l,h)
    if d is None:return [(0,)*33+(-1,)]
    result=[]
    def pair(a,b):
        if a>b:a,b=b,a
        return -d[b][a],d[a][b]
    for i,plus,minus,n,den in relations(w):
        if den<0:den=-den
        if any(pair(i,j)[0]==0 for j in minus):continue
        for choice in (0,1,2):
            row=[0]*34;row[-1]=logarithm(den)[1]-logarithm(n)[0]
            for group,s in ((plus,1),(minus,-1)):
                for j in group:
                    m,b=line(*pair(i,j),s>0,choice)
                    a,z=sorted((i,j))
                    row[a]-=s*m*q;row[z]+=s*m*q;row[-1]+=s*b
            result.append(root57.norm(row))
    return result

@contextmanager
def enhanced(q):
    with rank62.enhanced(q):
        old=marked57.model57
        def model(w,l,h,use):
            return root57.Data(w,old(w,l,h,use).rows+rows(w,l,h,q))
        marked57.model57=model
        try:yield
        finally:marked57.model57=old

def search(w,q=2048,depth=7,rounds=7,sub=3):
    with enhanced(q):
        tree=marked57.run(w,depth,rounds,sub)
        if tree:return [q,tree]
def replay(w,p):
    q,t=p;assert q in (1024,2048)
    with enhanced(q):return marked57.replay(w,t)
