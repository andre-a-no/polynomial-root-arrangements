"""Translation charts fixed by roots of successive primitives and exact polar signs."""
from base55 import *
from cone55 import plus,times,scale
from functools import lru_cache
from itertools import combinations_with_replacement
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from search53 import both_shapes,qbounds
from shape_bounds50 import vectors
from verify_lp49 import dirs
import math,subprocess
def layout(w,base,ranks):
    roots=[i for i,c in enumerate(w) if int(c)==base];chosen=[roots]
    for j,k in enumerate(ranks):
        group=[i for i,c in enumerate(w) if int(c)==base-j-1];chosen.append([group[k]])
    ids=sorted(sum(chosen,[]));return tuple(tuple(ids.index(i) for i in g) for g in chosen),ids+[w.index('6')]
@lru_cache(maxsize=12)
def build(base,geom,multisite=False):
    n=7-base;dim=n-1+len(geom)-1;one={(0,)*dim:1}
    units=[{tuple(int(i==j) for j in range(dim)):1} for i in range(dim)]
    marks=[scale(plus(*units[:i]),n) for i in range(dim+1)]
    X=[marks[i] for i in geom[0]];marks.append(plus(*(plus(*units[:i]) for i in geom[0])))
    p=[one]
    for x in X:p=[plus(a,scale(times(b,x),-1)) for a,b in zip([{},*p],[*p,{}])]
    p=[scale(c,5040) for c in p];h0=base-len(geom)+1
    for d in range(base-1,-1,-1):
        cs=[]
        for k,c in enumerate(p):
            assert all(v%(k+1)==0 for v in c.values())
            cs.append({i:v//(k+1) for i,v in c.items()})
        p=[{},*cs]
        if d>=h0:
            anchor=marks[geom[base-d][0]];v={}
            for c in p[::-1]:v=plus(times(v,anchor),c)
            p[0]=scale(v,-1)
    @lru_cache(None)
    def h(ids,k):
        if not k:return one
        if not ids:return {}
        return plus(h(ids[:-1],k),times(marks[ids[-1]],h(ids,k-1)))
    @lru_cache(None)
    def dd(d,ids):
        return plus(*(scale(times(co,h(ids,k-d-len(ids)+1)),math.factorial(k)//math.factorial(k-d)) for k,co in enumerate(p) if k>=d+len(ids)-1))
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
    rules=[];faces=[];sz=len(marks)
    for d in range(7):
        for k in range(8-d):
            if k+d<h0:continue
            tuples=[(a,)*(k+1) for a in range(sz)]+[(a,)*i+(b,)*(k+1-i) for a in range(sz) for b in range(a+1,sz) for i in range(1,k+1)]
            if multisite and 2<=k<=4:
                tuples.extend(ids for ids in combinations_with_replacement(range(sz),k+1) if len(set(ids))>=3)
            for ids in tuples:
                ind=register(dd(d,ids),7-d-k)
                if ind:rules.append((d,ids,ind))
    if h0==1:
        levels=[dd(0,(i,)) for i in range(sz)]
        for a,b in combinations_with_replacement(range(sz),2):
            if a!=b:faces.append((a,b,register(plus(levels[b],scale(levels[a],-1)),7)))
    elif h0==2:
        pairs=list(combinations_with_replacement(range(sz),2));forms=[dd(0,pair) for pair in pairs]
        for i,a in enumerate(pairs):
            for j in range(i+1,len(pairs)):faces.append((a,pairs[j],register(plus(forms[j],scale(forms[i],-1)),6)))
    return polys,rules,faces
def shape_polynomial(base,geom):
    from shapes55 import polynomial
    return polynomial(base,geom)
def constraints(w,base,ranks,multisite=False):
    geom,pos=layout(w,base,ranks);polys,rules,faces=build(base,geom,multisite)
    h0=base-len(ranks)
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
    if h0==1:
        for a,b,k in faces:
            x,y=sign(0,(a,)),sign(0,(b,))
            if k and x!=y and x*y<=0:selected.add(k*(1 if y>x else -1))
    elif h0==2:
        def direction(pair):
            a,b=pair
            if a==b:return sign(1,(a,))
            s,t=sign(0,(a,)),sign(0,(b,))
            return (t-s)*(1 if pos[a]<pos[b] else -1)
        for a,b,k in faces:
            x,y=direction(a),direction(b)
            if x*y<0 and k:selected.add(k*(1 if y>x else -1))
    return sorted(selected)
def cuts(w,base,ranks,sb,qb):
    geom,points=layout(w,base,ranks);nodes=points[:-1];mu=w.index('6')
    n=len(geom[0]);dim=len(nodes)-1;outer=[[int(i<t)*n for i in range(dim)] for t in range(dim+1)]
    rep={k:v for k,v in zip(nodes,outer)};rep[mu]=[sum(outer[t][i] for t in geom[0])//n for i in range(dim)]
    cuts=set()
    def enter(row):
        if min(row)<0:cuts.add(tuple(int(v)//math.gcd(*map(int,row)) for v in row))
    # Preserve the projected parent directions if their root positions are known.
    for d,dirs0,bd in [(2,vectors(),sb),(1,dirs(),qb)]:
        roots=[i for i,c in enumerate(w) if int(c)==d]
        if not all(i in rep for i in roots):continue
        for direction,b in zip(dirs0,bd):
            if b<=min(direction)*65536:continue
            row=[sum((65536*c-b)*(rep[y][j]-rep[x][j]) for x,y,c in zip(roots,roots[1:],direction)) for j in range(dim)];enter(row)
    # Strict order of the centroid relative to every defining marker.
    for j in nodes:
        if j==mu:continue
        sg=1 if mu>j else -1;enter([sg*(a-b) for a,b in zip(rep[mu],rep[j])])
    return sorted(cuts)
def systemfile(base,geom,f,multisite=False):
    polys,rules,faces=build(base,geom,multisite);dim=len(sum((list(g) for g in geom),[]))-1
    with f.open('w')as h:
        print(dim,len(polys),file=h)
        for deg,vs,cols in polys:print(deg,*(v*math.prod(math.factorial(k) for k in c) for v,c in zip(vs,cols)),file=h)
def spec(mode):
    mode=mode.removeprefix('z');return int(mode[1]),tuple(map(int,mode[3:]))
def worker(arg):
    mode,geom,rows,part,cap=arg;d=W/mode;base,ranks=spec(mode)
    f=d/f'{part}.in';o=f.with_suffix('.proof');sysfile=f.with_suffix('.system');systemfile(base,geom,sysfile,mode.startswith('z'))
    with f.open('w')as out:
        for w,sb,qb in rows:
            rs=constraints(w,base,ranks,mode.startswith('z'));cs=cuts(w,base,ranks,sb,qb)
            print(w,len(rs),*rs,len(cs),*(v for row in cs for v in row),file=out)
    subprocess.run([W/'mixbin',sysfile,f,o,str(cap)],check=True)
def run():
    modes=sys.argv[1].split(',');num=int(sys.argv[2]);workers=int(sys.argv[3]);cap=int(sys.argv[4])
    subprocess.run(['g++','-O3','-std=c++17',P/'cone55.cpp','-o',W/'mixbin'],check=True)
    sb=both_shapes();qb=qbounds();jobs=[];targets={}
    for mode in modes:
        base,ranks=spec(mode);ws=ordered(mode)[:num];targets[mode]=ws;d=W/mode;d.mkdir(exist_ok=True);groups=defaultdict(list)
        for w in ws:groups[layout(w,base,ranks)[0]].append((w,sb[w],qb[w]))
        for j,(g,rows) in enumerate(groups.items()):
            # A single geometry shares one symbolic template.
            jobs.append((mode,g,rows,j,cap))
    with ProcessPoolExecutor(workers)as pool:
        for i,_ in enumerate(pool.map(worker,jobs,chunksize=1)):print(i+1,len(jobs),flush=True)
    for mode,ws in targets.items():(W/mode/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
