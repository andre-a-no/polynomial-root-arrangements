"""Linear bounds from signed divided differences of order n-2 at distinct markers."""
from functools import lru_cache
from contextlib import contextmanager
import numpy as np
import root57,marked57,rank62

@lru_cache(maxsize=32)
def subsets(w,n,sg):
    roots=root57.roots(w,n)
    sign=[0 if i in roots else (-1)**sum(j>i for j in roots) for i in range(28)]
    count=n-1
    allowed=[[i for i in range(28) if sign[i] in (0,sg*(-1)**(count-1-j))] for j in range(count)]
    result=[]
    def visit(prefix,low):
        if len(prefix)==count:result.append(prefix);return
        for i in allowed[len(prefix)]:
            if i>=low:visit((*prefix,i),i+1)
    visit((),0)
    return np.asarray(result,dtype=np.int16).reshape((-1,count))

def rows(w,l,h,q):
    lo=np.asarray(l,dtype=np.int64);hi=np.asarray(h,dtype=np.int64);answer=[]
    for n in range(3,8):
        lim=n*(n-1)*q*q
        for sg in (-1,1):
            ids=subsets(w,n,sg)
            if not len(ids):continue
            L=lo[ids];H=hi[ids];T=(L+H)//2
            sl=L.sum(axis=1);sh=H.sum(axis=1);st=T.sum(axis=1)
            if sg>0:
                slopes=(sl+sh)[:,None]+L+H
                const=-sl*sh-(L*H).sum(axis=1)-lim
            else:
                slopes=-2*(st[:,None]+T)
                const=lim+st*st+(T*T).sum(axis=1)
            mid=const+(slopes*T).sum(axis=1)
            ids0=np.lexsort((np.arange(len(mid)),mid))[:10]
            for i in ids0:
                row=[0]*34;row[-1]=int(const[i])
                for j,v in zip(ids[i],slopes[i]):row[int(j)]=q*int(v)
                answer.append(root57.norm(row))
    return answer

@contextmanager
def enhanced(q):
    with rank62.enhanced(q):
        old=marked57.model57
        def model(w,l,h,use):return root57.Data(w,old(w,l,h,use).rows+rows(w,l,h,q))
        marked57.model57=model
        try:yield
        finally:marked57.model57=old

def search(w,q=2048,depth=7,rounds=6,sub=3):
    with enhanced(q):
        tree=marked57.run(w,depth,rounds,sub)
        if tree:return [q,tree]
def replay(w,p):
    q,t=p;assert q in (1024,2048)
    with enhanced(q):return marked57.replay(w,t)
