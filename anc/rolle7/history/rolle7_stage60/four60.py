"""Generate mixed primitive/product directions with four moving-independent marks."""
from base60 import *
from four59 import power,extend
from functools import lru_cache
import random

@lru_cache(maxsize=1400)
def rows(code,pts):
    if not code:return [[{0:1}]*5]
    op=code[0];old=rows(code[1:],pts);n=len(old);a=pts[abs(op)-1]
    if op>0:return extend(old,a)
    result=[]
    for d in range(n+1):
        row=[]
        for x in range(5):
            h={}
            if d<n:
                for i,v in old[d][x].items():
                    for j,q in power(a,x,1):h[i+j]=h.get(i+j,0)+(n-d)*v*q
            if d:
                for m,v in old[d-1][x].items():h[m]=h.get(m,0)+d*v
            row.append({m:v for m,v in h.items() if v})
        result.append(row)
    return result

def make(dest,number):
    rng=random.Random(606194);seen=set();lookup={};f=(dest/'programfour.dat').open('w')
    while len(lookup)<number:
        z=rng.choices([1,2,3,4],k=7)
        if len(set(z))!=4:continue
        for j in rng.sample(range(6),rng.choice([1,2,2,3,4])):z[j]=-z[j]
        code=tuple(z);data=[]
        def pair(d):
            v=d.values()
            return (0,0) if not v else (1 if min(v)>0 else -1,-1 if max(v)<0 else 1)
        for slot in range(5):
            t=rows(code,tuple(i for i in range(5) if i!=slot))
            for r in t[:7]:data.extend(pair(r[slot]))
        for anchor in range(4):
            for r in t[:7]:data.extend(pair(r[anchor]))
        key=tuple(data)
        if key in seen:continue
        seen.add(key);name='V'+str(len(lookup));lookup[name]=code
        print(name,7,4,1,*data,file=f)
    f.close();(dest/'programfour.json').write_text(json.dumps(lookup))
if __name__=='__main__':make(WORK,int(sys.argv[1]))
