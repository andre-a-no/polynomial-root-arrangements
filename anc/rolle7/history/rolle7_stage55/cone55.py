"""Polynomial conditions on adjacent gaps, divided differences at exact affine markers."""
from base55 import *
from functools import lru_cache
from itertools import combinations_with_replacement
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np,math,subprocess
from search53 import both_shapes,qbounds
from shape_bounds50 import vectors
from verify_lp49 import dirs
def plus(*polys):
    v=defaultdict(int)
    for p in polys:
        for i,k in p.items():v[i]+=k
    return {i:k for i,k in v.items() if k}
def times(a,b):
    v=defaultdict(int)
    for i,k in a.items():
        for j,h in b.items():v[tuple(x+y for x,y in zip(i,j))]+=k*h
    return dict(v)
def scale(p,k):return {i:int(k*v) for i,v in p.items() if k*v}
@lru_cache(maxsize=2)
def system(layer):
    n=7-layer;dim=n-1;zero=(0,)*dim;one={zero:1}
    units=[{tuple(int(i==j) for j in range(dim)):1} for i in range(dim)]
    X=[scale(plus(*units[:i]),n) for i in range(n)]
    M=plus(*(scale(u,n-1-i) for i,u in enumerate(units)));marks=X+[M]
    p=[one]
    for x in X:p=[plus(a,scale(times(b,x),-1)) for a,b in zip([{},*p],[*p,{}])]
    # F is the integral (layer=1) or second integral (layer=2) of the root polynomial.
    coeff=[{}]*layer+[scale(c,420*math.factorial(k)//math.factorial(k+layer)) for k,c in enumerate(p)]
    @lru_cache(None)
    def h(ids,k):
        if not k:return one
        if not ids:return {}
        return plus(h(ids[:-1],k),times(marks[ids[-1]],h(ids,k-1)))
    @lru_cache(None)
    def dd(d,ids):
        order=len(ids)-1
        return plus(*(scale(times(co,h(ids,k-d-order)),math.factorial(k)//math.factorial(k-d)) for k,co in enumerate(coeff) if k>=d+order))
    @lru_cache(None)
    def exps(k):return [tuple(ids.count(i) for i in range(dim)) for ids in combinations_with_replacement(range(dim),k)]
    cache={};polys=[]
    def register(p,degree):
        cols=exps(degree);vals=tuple(p.get(exp,0) for exp in cols);g=math.gcd(*vals)
        if not g:return 0
        vals=tuple(v//g for v in vals);key=(degree,vals)
        if key in cache:return cache[key]
        i=len(polys)+1;polys.append((degree,vals,cols));cache[key]=i;cache[degree,tuple(-v for v in vals)]=-i
        return i
    rules=[];faces=[]
    for d in range(7):
        for k in range(8-d):
            if k+d<layer:continue
            for ids in combinations_with_replacement(range(n+1),k+1):
                if len(set(ids))>2:continue
                ind=register(dd(d,ids),7-d-k)
                if ind:rules.append((d,ids,ind))
    if layer==1:
        levels=[dd(0,(i,)) for i in range(n+1)]
        for a,b in combinations_with_replacement(range(n+1),2):
            if a!=b:faces.append((a,b,register(plus(levels[b],scale(levels[a],-1)),7)))
    else:
        allpairs=list(combinations_with_replacement(range(n+1),2));forms=[dd(0,pair) for pair in allpairs]
        for i,a in enumerate(allpairs):
            for j in range(i+1,len(allpairs)):faces.append((a,allpairs[j],register(plus(forms[j],scale(forms[i],-1)),6)))
    return polys,rules,faces
def constraints(w,layer):
    n=7-layer;pos=[j for j,c in enumerate(w) if int(c)==layer]+[w.index('6')]
    polys,rules,faces=system(layer)
    @lru_cache(None)
    def sign(d,ids):
        coords=sorted(pos[i] for i in ids);a=coords[0];b=coords[-1];der=d+len(ids)-1
        if a==b:return 0 if int(w[a])==der else (-1)**w[a+1:].count(str(der))
        if str(der) not in w[a+1:b]:return (-1)**w[a+1:].count(str(der))
        for i in range(len(ids)):
            for j in range(i+1,len(ids)):
                if ids[i]==ids[j]:continue
                l=sign(d,ids[:i]+ids[i+1:]);r=sign(d,ids[:j]+ids[j+1:])
                if l!=2 and r!=2 and l*r<=0:return ((l>r)-(l<r))*(1 if pos[ids[i]]<pos[ids[j]] else -1)
        return 2
    selected=set()
    for d,ids,k in rules:
        s=sign(d,ids)
        if s in (1,-1):selected.add(k*s)
    if layer==1:
        for a,b,k in faces:
            x,y=sign(0,(a,)),sign(0,(b,))
            if x!=y and k:selected.add(k*(1 if y>x else -1))
    else:
        def direction(pair):
            a,b=pair
            if a==b:return sign(1,(a,))
            s,t=sign(0,(a,)),sign(0,(b,))
            return (t-s)*(1 if pos[a]<pos[b] else -1)
        for a,b,k in faces:
            x,y=direction(a),direction(b)
            if x*y<0 and k:selected.add(k*(1 if y>x else -1))
    return sorted(selected)
def write_system(layer,f):
    polys,rules,faces=system(layer);dim=6-layer
    with f.open('w')as h:
        print(dim,len(polys),file=h)
        for deg,vs,cols in polys:
            # Convert from monomials to Bernstein coefficients, scaled by deg! (integer).
            z=[v*math.prod(math.factorial(k) for k in c) for v,c in zip(vs,cols)]
            print(deg,*z,file=h)
def run():
    layer=int(sys.argv[1]);mode=f'cone{layer}';d=W/mode;d.mkdir(exist_ok=True);ws=ordered(mode)[:int(sys.argv[2])];sysfile=d/'system';write_system(layer,sysfile)
    ds=(both_shapes() if layer==2 else qbounds());dirs0=list(vectors() if layer==2 else dirs())
    exe=W/'cone';subprocess.run(['g++','-O3','-std=c++17',P/'cone55.cpp','-o',exe],check=True)
    split=int(sys.argv[3])
    def job(j):
        items=ws[j::split];f=d/f'{j}.in';o=f.with_suffix('.proof')
        with f.open('w')as h:
            for w in items:
                rules=constraints(w,layer);cuts=[[65536*a-b for a in v] for v,b in zip(dirs0,ds[w]) if b>min(v)*65536]
                print(w,len(rules),*rules,len(cuts),*(v for row in cuts for v in row),file=h)
        subprocess.run([exe,sysfile,f,o,sys.argv[4]],check=True)
    with ThreadPoolExecutor(split)as pool:list(pool.map(job,range(split)))
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
