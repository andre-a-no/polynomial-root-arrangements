"""Generate fourth-anchor direction tables by exact Taylor propagation."""
from itertools import product,combinations_with_replacement
from math import comb
from functools import lru_cache
from pathlib import Path
import random,sys
# Encode a homogeneous monomial in four spacings by the first three exponents.
# The fourth is recovered from the total degree at each multiplication.
@lru_cache(None)
def power(a,b,n):
    if a==b:return ()
    out={}
    for t in combinations_with_replacement(range(min(a,b),max(a,b)),n):
        idx=sum((1<<(3*i)) if i<3 else 0 for i in t)
        c=1;left=n
        for i in range(4):
            h=t.count(i);c*=comb(left,h);left-=h
        out[idx]=c*((-1)**n if a>b else 1)
    return tuple(out.items())

def extend(rows,anchor):
    k=len(rows);new=[]
    for x in range(5):
        a={}
        for i,h in enumerate(rows,1):
            c=comb(k,i)
            for u,v in h[anchor].items():
                for j,q in power(anchor,x,i):
                    a[u+j]=a.get(u+j,0)+c*q*v
        new.append({u:v for u,v in a.items() if v})
    return [new,*rows]

def make(path):
    def pair(values):
        if not values:return (0,0)
        return (-1 if min(values)<0 else 1,1 if max(values)>0 else -1)
    with path.open('w')as f:
        def walk(code,T):
            if len(code)==7:
                if len(set(code))<4:return
                vals=[]
                for slot in range(5):
                    for row in T[slot][:7]:vals.extend(pair(row[slot].values()))
                for anchor in range(4):
                    for row in T[4][:7]:vals.extend(pair(row[anchor].values()))
                name=''.join(map(str,code))+'m'
                print(name,7,4,1,*vals,file=f)
                return
            for j in range(4):
                if len(set((j,)+code))+6-len(code)<4:continue
                more=[extend(t,j+(j>=slot)) for slot,t in enumerate(T)]
                walk((j,)+code,more)
        walk((),[[[{0:1}]*5] for _ in range(5)])
if __name__=='__main__':make(Path(sys.argv[1]))
