"""Coordinates fixed by blocks of roots of non-consecutive derivatives."""
from base56 import *
from cone55 import plus,times,scale
from checkcone55 import basis
from functools import lru_cache
from itertools import combinations_with_replacement,combinations
from math import gcd,prod,factorial
def factors(X,one):
    p=[one]
    for x in X:p=[plus(a,scale(times(b,x),-1)) for a,b in zip([{},*p],[*p,{}])]
    return p
def multiply(p,q):
    r=[{} for _ in range(len(p)+len(q)-1)]
    for i,a in enumerate(p):
        for j,b in enumerate(q):r[i+j]=plus(r[i+j],times(a,b))
    return r
def quotient(f,roots,one):
    h=factors(roots,one);n=len(roots);r=list(f);q=[{} for _ in range(len(f)-n)]
    for j in range(len(q)-1,-1,-1):
        q[j]=r[j+n]
        for k in range(n):r[j+k]=plus(r[j+k],scale(times(q[j],h[k]),-1))
    return h,q
def layout(w,b,selection):
    levels=[[i for i,c in enumerate(w) if int(c)==d] for d in range(7)]
    a=[(b,levels[b])]+[(d,[levels[d][r] for r in ranks]) for d,ranks in selection]
    pos=sorted(x for d,g in a for x in g)
    geom=tuple((d,tuple(pos.index(i) for i in g)) for d,g in a)
    extra=[]
    if b!=6:extra.append(w.index('6'))
    for d,g in a:
        if len(levels[d])==len(g)+1:extra.extend(i for i in levels[d] if i not in g)
    return geom,tuple(pos+extra)
def primitives(geom):
    base,first=geom[0];dim=sum(len(g) for d,g in geom)-1;n=len(first);one={(0,)*dim:1}
    us=[{tuple(int(i==j) for j in range(dim)):1} for i in range(dim)]
    marks=[scale(plus(*us[:i]),n) for i in range(dim+1)];mean=plus(*(plus(*us[:i]) for i in first))
    groups=dict(geom);allmarks={k:list(g) for k,g in geom}
    if base!=6:allmarks[6]=[len(marks)];marks.append(mean)
    for d,g in geom:
        if len(g)==6-d:
            root=plus(scale(mean,7-d),*(scale(marks[i],-1) for i in g))
            allmarks[d].append(len(marks));marks.append(root)
    p=[scale(c,420**7) for c in factors([marks[i] for i in first],one)]
    for d in range(base-1,-1,-1):
        assert all(v%(k+1)==0 for k,c in enumerate(p) for v in c.values())
        p=[{}]+[{e:v//(k+1) for e,v in c.items()} for k,c in enumerate(p)]
        if d in groups:
            h,q=quotient(p,[marks[i] for i in groups[d]],one);p=multiply(h,q)
    return dim,one,marks,allmarks,p
def differential(p,d):
    return [scale(c,factorial(j+d)//factorial(j)) for j,c in enumerate(p[d:])]
class Registry:
    def __init__(self,n):self.n=n;self.data=[];self.lookup={}
    def add(self,p,d):
        cols=basis(self.n,d)[0]
        if not p:return 0
        assert all(sum(k)==d for k in p)
        v=tuple(p.get(k,0)*prod(factorial(i) for i in k) for k in cols)
        g=gcd(*v);v=tuple(i//g for i in v);key=(d,v)
        if key not in self.lookup:
            j=len(self.data)+1;self.data.append(key);self.lookup[key]=j;self.lookup[d,tuple(-u for u in v)]=-j
        return self.lookup[key]
@lru_cache(maxsize=3)
def build(geom):
    n,one,X,known,p=primitives(geom);h0=geom[-1][0];reg=Registry(n);rules=[];order=[];faces=[]
    @lru_cache(None)
    def hom(ids,k):
        if not k:return one
        if not ids:return {}
        return plus(hom(ids[:-1],k),times(X[ids[-1]],hom(ids,k-1)))
    @lru_cache(None)
    def dd(d,ids):
        return plus(*(scale(times(co,hom(ids,k-d-len(ids)+1)),factorial(k)//factorial(k-d)) for k,co in enumerate(p) if k>=d+len(ids)-1))
    for a,b in combinations(range(len(X)),2):
        j=reg.add(plus(X[b],scale(X[a],-1)),1)
        if j:order.append((a,b,j))
    for d in range(7):
        for k in range(max(0,h0-d),7-d):
            for ids in combinations_with_replacement(range(len(X)),k+1):
                if len(set(ids))>2:continue
                idx=reg.add(dd(d,ids),7-d-k)
                if idx:rules.append((d,ids,idx))
    pairs=list(combinations_with_replacement(range(len(X)),2))
    if h0==2:
        forms=[dd(0,ab) for ab in pairs]
        for i,j in combinations(range(len(pairs)),2):
            k=reg.add(plus(forms[j],scale(forms[i],-1)),6)
            if k:faces.append((pairs[i],pairs[j],k))
    if h0==1:
        for i,j in combinations(range(len(X)),2):
            k=reg.add(plus(dd(0,(j,)),scale(dd(0,(i,)),-1)),7)
            if k:faces.append(((i,),(j,),k))
    return n,reg,rules,order,faces
def signfn(w,pos):
    @lru_cache(None)
    def sign(d,ids):
        coords=sorted(pos[i] for i in ids);a=coords[0];b=coords[-1];der=d+len(ids)-1;c=str(der)
        if a==b:return 0 if int(w[a])==der else (-1)**w[a+1:].count(c)
        if c not in w[a+1:b]:return (-1)**w[a+1:].count(c)
        for i,j in combinations(range(len(ids)),2):
            if ids[i]==ids[j]:continue
            u=sign(d,ids[:i]+ids[i+1:]);v=sign(d,ids[:j]+ids[j+1:])
            if u!=2 and v!=2 and u*v<=0:return ((u>v)-(u<v))*(1 if pos[ids[i]]<pos[ids[j]] else -1)
        return 2
    return sign
def constraints(w,geom,pos):
    n,reg,rules,order,faces=build(geom);sign=signfn(w,pos)
    allowed={k*(1 if pos[a]<pos[b] else -1) for a,b,k in order}
    for d,ids,k in rules:
        t=sign(d,ids)
        if abs(t)==1:allowed.add(k*t)
    @lru_cache(None)
    def level(ab):
        if len(ab)==1:return sign(0,ab)
        a,b=ab
        if a==b:return sign(1,(a,))
        return (sign(0,(b,))-sign(0,(a,)))*(1 if pos[a]<pos[b] else -1)
    for f,g,k in faces:
        a,b=level(f),level(g)
        if len(f)==1 and a!=b and a*b<=0 or len(f)==2 and a*b<0:allowed.add(k*(1 if b>a else -1))
    return allowed
def parse(s):
    v=s.split('_');return int(v[0]),tuple((int(z[0]),tuple(map(int,z[1:]))) for z in v[1:])
def name(b,sel):return '_'.join([str(b),*(str(d)+''.join(map(str,rs)) for d,rs in sel)])
