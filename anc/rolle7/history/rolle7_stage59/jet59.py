"""Integer jet values for polynomials defined by one zero of each derivative."""
from functools import lru_cache
from itertools import product
from math import comb

# In a specified ordering of the evaluation point and three anchors, successive
# distances are independent positive variables. Keys are exponent triples.
ONE = {(0,0,0): 1}

@lru_cache(None)
def power(left,right,n):
    if n==0:
        return ONE
    if left==right:
        return {}
    s=(-1)**n if right<left else 1
    lo,hi=sorted([left,right])
    terms={}
    for i in range(n+1):
        for j in range(n-i+1):
            t=(i,j,n-i-j)
            if all(lo<=r<hi or x==0 for r,x in enumerate(t)):
                terms[t]=s*comb(n,i)*comb(n-i,j)
    return terms

def add_product(result, a,b,scalar):
    for (i,j,k),v in a.items():
        for (u,y,z),t in b.items():
            key=(i+u,j+y,k+z)
            result[key]=result.get(key,0)+v*t*scalar

@lru_cache(12000)
def jets(code,points):
    # value of the dth derivative divided by d!, at all four ordered nodes.
    # Appending an antiderivative below a suffix shifts all factorial weights.
    n=len(code)
    rows=[[ONE]*4]
    for q in reversed(code):
        origin=points[q]
        row=[]
        for x in range(4):
            value={}
            for power_index,higher in enumerate(rows,1):
                # normalized by (degree-d)! for integer coefficient propagation
                add_product(value,higher[origin],power(origin,x,power_index),comb(len(rows),power_index))
            row.append({k:v for k,v in value.items() if v})
        rows.insert(0,row)
    return rows

@lru_cache(6000)
def signs(code):
    k=len(code)
    interior=[];pins=None
    for slot in range(4):
        pts=tuple(i for i in range(4) if i!=slot)
        values=jets(code,pts)
        def pair(d,i):
            coeffs=values[d][i].values() if d<=k else []
            if not coeffs:return (0,0)
            s=[1 if a>0 else -1 for a in coeffs];return (min(s),max(s))
        interior.append([pair(d,slot) for d in range(7)])
        if slot==3:
            pins=[[pair(d,j) for d in range(7)] for j in range(3)]
    return interior,pins

def forced_finite(code,g):
    k=len(code)
    return (k<=4 or k==5 and g==1 or
            any(code[d]==code[d+1] for d in range(1,k-1)) or
            (k>=3 and code[0]==code[1]==code[2]))
def kind(code,g):
    if len(code)==7 and g<0:return 'drop'
    return 'finite' if forced_finite(code,g) else 'limit'

def make(path):
    import json
    from pathlib import Path
    dest=Path(path);catalog={}
    with (dest/'jets.dat').open('w') as f:
        for k in (7,6,5,4,3):
            for code in product(range(3),repeat=k):
                if len(set(code))!=3:continue
                inside,on=signs(code)
                for g in (-1,1):
                    end=kind(code,g);name=''.join(map(str,code))+('p' if g>0 else 'm')
                    vals=[name,k,3,dict(finite=0,drop=1,limit=2)[end]]
                    for tier in [*inside,*on]:
                        for lo,hi in tier:vals.extend(sorted([-g*lo,-g*hi]))
                    f.write(' '.join(map(str,vals))+'\n')
                    catalog[name]=[list(code),g]
    (dest/'jets.json').write_text(json.dumps(catalog))
    print(len(catalog),flush=True)

if __name__=='__main__':
    import sys
    make(sys.argv[1])
