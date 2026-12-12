"""One three-dimensional parametrization containing all six highest-order markers."""
from base55 import *
from cone55 import times,plus,scale
from functools import lru_cache
from itertools import combinations_with_replacement
from concurrent.futures import ProcessPoolExecutor
import numpy as np,math,subprocess
def marker_positions(w,ranks):
    return [j for j,c in enumerate(w) if c=='4']+[j for j,c in enumerate(w) if c=='5']+[w.index('6')]+[[j for j,c in enumerate(w) if c==str(d)][r] for d,r in zip((3,2),ranks)]
@lru_cache(maxsize=1)
def system():
    dim=4;one={(0,)*dim:1}
    U,V,A,B=[{tuple(int(i==j) for j in range(dim)):1} for i in range(dim)]
    h=plus(U,V);l=scale(h,2);l2=times(l,l);u2=times(U,U);ul=times(U,l);D=plus(l2,scale(ul,-1),u2)
    anchors=[plus(scale(D,-2),scale(u2,3)),plus(D,scale(ul,-3)),plus(D,scale(ul,3),scale(u2,-3)),
             scale(D,-1),D,{},plus(scale(D,-3),scale(times(A,h),12)),plus(scale(D,-4),scale(times(B,h),16))]
    p=[one]
    for x in anchors[:3]:p=[plus(a,scale(times(b,x),-1)) for a,b in zip([{},*p],[*p,{}])]
    p=[scale(c,5040) for c in p]
    for d in (3,2,1,0):
        c=[{}]
        for j,a in enumerate(p):
            assert all(x%(j+1)==0 for x in a.values());c.append({i:x//(j+1) for i,x in a.items()})
        p=c
        if d>=2:
            x=anchors[9-d];v={}
            for t in p[::-1]:v=plus(times(v,x),t)
            p[0]=scale(v,-1)
    @lru_cache(None)
    def hom(ids,k):
        if not k:return one
        if not ids:return {}
        return plus(hom(ids[:-1],k),times(anchors[ids[-1]],hom(ids,k-1)))
    @lru_cache(None)
    def expr(d,ids):
        return plus(*(scale(times(co,hom(ids,k-d-len(ids)+1)),math.factorial(k)//math.factorial(k-d)) for k,co in enumerate(p) if k>=d+len(ids)-1))
    @lru_cache(None)
    def basis(k):return [tuple(ids.count(i) for i in range(dim)) for ids in combinations_with_replacement(range(dim),k)]
    cache={};polys=[]
    def add(p,deg):
        cols=basis(deg);v=tuple(p.get(c,0) for c in cols);g=math.gcd(*v)
        if not g:return 0
        v=tuple(i//g for i in v)
        if (deg,v) not in cache:
            i=len(polys)+1;polys.append((deg,v,cols));cache[deg,v]=i;cache[deg,tuple(-z for z in v)]=-i
        return cache[deg,v]
    order=[];rules=[];faces=[]
    for i in range(8):
        for j in range(i+1,8):order.append((i,j,add(plus(anchors[j],scale(anchors[i],-1)),2)))
    for d in range(2,7):
        for i in range(8):rules.append((d,(i,),add(expr(d,(i,)),2*(7-d))))
    # The sign of any determined two-point divided difference of order >=2-d is also necessary.
    for d in range(5):
        for k in range(max(1,2-d),7-d):
            for i in range(8):
                for j in range(i+1,8):
                    for z in range(1,k+1):
                        ids=(i,)*z+(j,)*(k+1-z);rules.append((d,ids,add(expr(d,ids),2*(7-d-k))))
    pairs=list(combinations_with_replacement(range(8),2));forms=[expr(0,pair) for pair in pairs]
    for i,a in enumerate(pairs):
        for j in range(i+1,len(pairs)):
            faces.append((a,pairs[j],add(plus(forms[j],scale(forms[i],-1)),12)))
    return polys,order,rules,faces
def constraints(w,ranks):
    pos=marker_positions(w,ranks);p,order,rules,faces=system()
    @lru_cache(None)
    def sign(d,ids):
        ix=sorted(pos[i] for i in ids);a=ix[0];b=ix[-1];z=d+len(ix)-1
        if a==b:return 0 if int(w[a])==z else (-1)**w[a+1:].count(str(z))
        if str(z) not in w[a+1:b]:return (-1)**w[a+1:].count(str(z))
        for i in range(len(ids)):
            for j in range(i+1,len(ids)):
                if ids[i]==ids[j]:continue
                l=sign(d,ids[:i]+ids[i+1:]);r=sign(d,ids[:j]+ids[j+1:])
                if l!=2 and r!=2 and l*r<=0:return ((l>r)-(l<r))*(1 if pos[ids[i]]<pos[ids[j]] else -1)
        return 2
    selected={k*(1 if pos[a]<pos[b] else -1) for a,b,k in order if k}
    for d,ids,k in rules:
        if k:
            s=sign(d,ids)
            if s in (1,-1):selected.add(k*s)
    @lru_cache(None)
    def direction(pair):
        a,b=pair
        if a==b:return sign(1,(a,))
        return (sign(0,(b,))-sign(0,(a,)))*(1 if pos[a]<pos[b] else -1)
    for a,b,k in faces:
        x,y=direction(a),direction(b)
        if x*y<0 and k:selected.add(k*(1 if y>x else -1))
    return sorted(selected)
def colorkey(w,ranks):
    pos=marker_positions(w,ranks)
    return tuple(tuple(w[:i].count(str(d)) for d in range(7)) for i in pos)
def prepare():
    d=W/'rational';d.mkdir(exist_ok=True);binary=d/'cone'
    s=(P/'cone55.cpp').read_text().replace('k<=7;k++','k<=12;k++');f=d/'cone.cpp';f.write_text(s)
    subprocess.run(['g++','-O3','-std=c++17',f,'-o',binary],check=True)
    opt=d/'system'
    with opt.open('w')as out:
        p=system()[0];print(4,len(p),file=out)
        for deg,v,cols in p:print(deg,*(z*math.prod(math.factorial(k) for k in c) for z,c in zip(v,cols)),file=out)
def job(arg):
    mode,ws,limit=arg;ranks=tuple(map(int,mode[1:]));d=W/mode;d.mkdir(exist_ok=True);index={}
    for w in ws:index.setdefault(colorkey(w,ranks),[]).append(w)
    f=d/'all.in';o=f.with_suffix('.proof')
    with f.open('w')as h:
        for zz in index.values():
            w=zz[0];r=constraints(w,ranks);print(w,len(r),*r,0,file=h)
    (d/'classes.json.gz').write_bytes(gzip.compress(json.dumps({v[0]:v for v in index.values()},separators=(',',':')).encode(),mtime=0))
    subprocess.run([W/'rational/cone',W/'rational/system',f,o,str(limit)],check=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
def run():
    prepare();modes=sys.argv[1].split(',');n=int(sys.argv[2]);limit=int(sys.argv[4])
    with ProcessPoolExecutor(int(sys.argv[3]))as pool:
        for i,_ in enumerate(pool.map(job,((m,ordered(m)[:n],limit) for m in modes))):print(i+1,len(modes),flush=True)
if __name__=='__main__':run()
