"""Cancel linear root differences of known strict sign before Bernstein subdivision."""
from trace56 import *
from random import Random
def linear_quotient(poly,f,n):
    pivot=next(i for i,v in enumerate(f) if v);lc=f[pivot]
    r=dict(poly);q={}
    for e in sorted(basis(n,sum(next(iter(poly))))[0],reverse=True):
        v=r.get(e,0)
        if not v:continue
        if not e[pivot] or v%lc:return
        a=list(e);a[pivot]-=1;term=tuple(a);b=v//lc;q[term]=b
        for j,c in enumerate(f):
            if c:
                a[j]+=1;k=tuple(a);r[k]=r.get(k,0)-b*c;a[j]-=1
    linear={tuple(int(k==i) for k in range(n)):c for i,c in enumerate(f) if c}
    assert not any(r.values()) and times(q,linear)==poly
    return q
@lru_cache(maxsize=3)
def system_c(geom,trace):
    dim,reg,*_=(system if trace else build)(geom);_,one,X,_,_=primitives(geom)
    us=[tuple(int(i==j) for j in range(dim)) for i in range(dim)];factors=[];tags=[];samples=[];seen=set();rng=Random(565521);prime=1000003
    for a,b in combinations(range(len(X)),2):
        f=tuple(X[b].get(u,0)-X[a].get(u,0) for u in us)
        if not any(f):continue
        h=gcd(*f);pivot=next(i for i,c in enumerate(f) if c);sg=1 if f[pivot]>0 else -1
        f=tuple(sg*c//h for c in f)
        if f in seen:continue
        seen.add(f);factors.append(f);tags.append((a,b,sg));v=[rng.randrange(2,prime) for j in us]
        v[pivot]=(-sum(v[i]*f[i] for i in range(dim) if i!=pivot)*pow(f[pivot],-1,prime))%prime;samples.append(v)
    powers={}
    for d in {d for d,v in reg.data}:
        ex=basis(dim,d)[0]
        powers[d]=[[prod(pow(c,i,prime) for c,i in zip(v,e))%prime for e in ex] for v in samples]
    pol=[];signs=[]
    for degree,values in reg.data:
        ex=basis(dim,degree)[0];raw=primitive_tuple([c*(factorial(degree)//prod(factorial(i) for i in e)) for c,e in zip(values,ex)])
        P0={e:c for e,c in zip(ex,raw) if c};sg=[]
        for j,f in enumerate(factors):
            if degree==len(sg) or sum((x%prime)*y for x,y in zip(raw,powers[degree][j]) if x)%prime:continue
            while sum(next(iter(P0)))>0:
                q=linear_quotient(P0,f,dim)
                if q is None:break
                sg.append(j);P0=q
        d=degree-len(sg);col=basis(dim,d)[0];values=primitive_tuple([P0.get(e,0)*prod(factorial(k) for k in e) for e in col]);pol.append((d,values))
        signs.append(tuple(j for j in set(sg) if sg.count(j)%2))
    return dim,pol,tags,signs
def primitive_tuple(v):
    g=gcd(*v);return tuple(c//g for c in v)
def active(w,g,pos,trace):
    n,ps,tags,fs=system_c(g,trace);rs=(constraints_trace if trace else constraints)(w,g,pos);par=[sg*(1 if pos[b]>pos[a] else -1) for a,b,sg in tags]
    return {i*prod(par[j] for j in fs[abs(i)-1]) for i in rs}
