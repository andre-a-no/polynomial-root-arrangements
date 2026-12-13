"""Two prescribed abscissas in a rational direction polynomial."""
from itertools import combinations
from functools import reduce
from math import comb,gcd
from pathlib import Path
import json
import sympy as sp

def polynomials():
    polys=set()
    for k in range(1,8):
        for size in range(1,k+1):
            for nonzero in combinations(range(k),size):
                indices=(*nonzero,k)
                for vanish in combinations(range(k),size):
                    M=sp.Matrix([[comb(i,d) if i>=d else 0 for i in indices] for d in vanish])
                    null=M.nullspace()
                    if len(null)!=1 or not all(null[0]):continue
                    v=null[0];den=sp.ilcm(*(a.q for a in v));z=[0]*(k+1)
                    for i,a in zip(indices,v):z[i]=int(a*den)
                    if z[-1]<0:z=[-a for a in z]
                    polys.add(tuple(z))
        polys.add((0,)*k+(1,))
    return sorted(polys,key=lambda z:(len(z),z))

def sign(x):return int(x>0)-int(x<0)
def exact(z):
    x=sp.symbols('x');p=sp.Poly.from_list(list(reversed(z)),gens=x);real=0
    for s,m in p.sqf_list()[1]:real+=m*s.count_roots(-sp.oo,sp.oo)
    return bool(real<len(z)-1 or any(m>=3 for s,m in p.sqf_list()[1]))

def details(z):
    k=len(z)-1;table=[]
    for d in range(7):
        a=[comb(j,d)*z[j] for j in range(d,k+1)]
        if not a:table.append([0]*8);continue
        n=len(a)-1;b=[sum(comb(j,h)*a[j] for j in range(h,n+1)) for h in range(n+1)]
        middle=[sum(a[j]*comb(n-j,h-j) for j in range(h+1)) for h in range(n+1)]
        row=[]
        for expansion in [[c*(-1)**j for j,c in enumerate(a)],middle,b]:
            ss=[sign(c) for c in expansion if c];row.extend((min(ss),max(ss)))
        table.append(row+[sign(a[0]),sign(b[0])])
    return table

def records(z,s):
    t=details(z);k=len(z)-1
    sectors=[]
    for j in range(3):
        for layer in t:
            a,b=layer[2*j:2*j+2];v=sorted([-s*a,-s*b]);sectors.extend(v)
    for j in range(2):
        for d,layer in enumerate(t):
            v=-s*layer[6+j];sectors.extend([int(v==0),v])
    return sectors
def make(d):
    zs=polynomials();out={};data=[];sig=set()
    for z in zs:
        k=len(z)-1;finite=exact(z);rs=details(z)
        for s in (1,-1):
            if k==7 and s<0:continue
            if not(finite or k<=4 or (k==5 and s>0)):continue
            v=records(z,s);key=tuple([k,*v])
            if key in sig:continue
            sig.add(key);index=len(data);name=f'H{index}'
            out[name]=[list(z),s];data.append(' '.join(map(str,[name,k,*v])))
    (d/'shape_data').write_text('\n'.join(data)+'\n');(d/'shapes.json').write_text(json.dumps(out))
    print(len(zs),len(data),flush=True)
if __name__=='__main__':make(Path(__file__).resolve().parent.parent/'w58')
