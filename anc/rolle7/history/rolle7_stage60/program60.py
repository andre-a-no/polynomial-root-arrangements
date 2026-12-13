"""Generate exact direction signs for anchored antiderivatives and linear factors."""
from base60 import *
from jet59 import ONE,add_product,power
from functools import lru_cache
from math import comb
import random

@lru_cache(maxsize=1800)
def rows(code,pts):
    if not code:return [[ONE]*4]
    op=code[0];old=rows(code[1:],pts);n=len(old);a=pts[abs(op)-1]
    if op>0:
        low=[]
        for x in range(4):
            value={}
            for k,prev in enumerate(old,1):add_product(value,prev[a],power(a,x,k),comb(n,k))
            low.append({m:v for m,v in value.items() if v})
        return [low,*old]
    result=[]
    for d in range(n+1):
        row=[]
        for x in range(4):
            h={}
            if d<n:add_product(h,old[d][x],power(a,x,1),n-d)
            if d:
                for m,v in old[d-1][x].items():h[m]=h.get(m,0)+d*v
            row.append({m:v for m,v in h.items() if v})
        result.append(row)
    return result

def make(dest,number=3700):
    rng=random.Random(606191);seen=set();lookup={};f=(dest/'programs.dat').open('w')
    while len(lookup)<number:
        code=tuple(rng.choices([1,2,3],k=7))
        if len(set(code))!=3:continue
        mult=set(rng.sample(range(6),rng.choice([1,2,2,3,4])))
        code=tuple(-t if i in mult else t for i,t in enumerate(code))
        data=[]
        def pair(p):
            z=p.values();return (0,0) if not z else (1 if min(z)>0 else -1, -1 if max(z)<0 else 1)
        for slot in range(4):
            t=rows(code,tuple(i for i in range(4) if i!=slot))
            for r in t[:7]:data.extend(pair(r[slot]))
        for anchor in range(3):
            for r in t[:7]:data.extend(pair(r[anchor]))
        key=tuple(data)
        if key in seen:continue
        seen.add(key);name='S'+str(len(lookup));lookup[name]=code
        print(name,7,3,1,*data,file=f)
    f.close();(dest/'programs.json').write_text(json.dumps(lookup))
if __name__=='__main__':make(WORK,int(sys.argv[1]) if len(sys.argv)>1 else 3700)
