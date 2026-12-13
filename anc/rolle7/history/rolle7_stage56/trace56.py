"""Symmetric sign tests at roots omitted from interpolation coordinates."""
from model56 import *
from itertools import product as cart
def divpoly(p,k):
    assert k>0 and all(v%k==0 for v in p.values());return {i:v//k for i,v in p.items()}
def primitive_poly(p):
    g=gcd(*(abs(v) for c in p for v in c.values()))
    return [divpoly(c,g) for c in p] if g>1 else p
def pack(v,den):
    g=gcd(den,*v.values());return divpoly(v,g),den//g
class Roots:
    def __init__(self,a,one):
        self.one=one;self.m=len(a)-1;self.c=next(iter(a[-1].values()));assert self.c>0
        self.a=[scale(v,self.c**(self.m-1-j)) for j,v in enumerate(a[:-1])]+[one]
        self.mom=[scale(one,self.m)]
    def powers(self,k):
        m=self.m
        while len(self.mom)<=k:
            j=len(self.mom)
            terms=[times(self.a[m-i],self.mom[j-i]) for i in range(1,min(j-1,m)+1)]
            if j<=m:terms.append(scale(self.a[m-j],j))
            self.mom.append(scale(plus(*terms),-1))
        return self.mom[k]
    def rem(self,f):
        n=len(f)-1;co=[scale(v,self.c**(n-i)) for i,v in enumerate(f)]
        for j in range(n,self.m-1,-1):
            t=co[j]
            for i in range(self.m):co[j-self.m+i]=plus(co[j-self.m+i],scale(times(t,self.a[i]),-1))
        return (co+[{} for i in range(self.m)])[:self.m],self.c**n
    def trace(self,f):
        r,den=self.rem(f);return pack(plus(*(times(v,self.powers(i)) for i,v in enumerate(r))),den)
    def elementary(self,f,cap):
        n=len(f)-1;upto=min(self.m,cap//n);r,den=self.rem(f);e=[self.one];mom=[{}];power=[self.one]
        for j in range(1,upto+1):
            power=multiply(power,r);s=plus(*(times(v,self.powers(i)) for i,v in enumerate(power)));mom.append(s)
            e.append(divpoly(plus(*(scale(times(e[j-i],mom[i]),(-1)**(i-1)) for i in range(1,j+1))),j))
        return e[1:]
def secpol(p,a):
    # For variable x, coefficients of (p(x)-p(a))/(x-a).
    q=[{} for _ in p[:-1]];t={}
    for i in range(len(p)-1,0,-1):t=plus(p[i],times(a,t));q[i-1]=t
    return q
@lru_cache(maxsize=3)
def system(geom):
    dim,one,X,known,p=primitives(geom);n,base,_,_,_=build(geom);reg=Registry(dim)
    # Copy the deterministic numbering of the parent interpolation template.
    reg.data=base.data.copy();reg.lookup=base.lookup.copy()
    b0=geom[-1][0];res={}
    for d in range(b0,7):
        a=differential(p,d);H,B=quotient(a,[X[i] for i in known.get(d,[])],one)
        assert multiply(H,B)==a
        if len(B)>=2:res[d]=primitive_poly(B)
    maps=[];element=[];ordered=[];products=[];lowforms=[];faces=[]
    if b0==2:
        for i,j in combinations_with_replacement(range(len(X)),2):
            pol=secpol(p,X[i]);v={}
            for c in pol[::-1]:v=plus(times(v,X[j]),c)
            lowforms.append((('ordinary',i,j),v,1))
    for d,A in res.items():
        m=len(A)-1
        if not 2<=m<=5:continue
        R=Roots(A,one);tests=[]
        for i,x in enumerate(X):tests.append((('site',i),[scale(x,-1),one]))
        for h,B in res.items():
            if h!=d:tests.append((('res',h),B))
        for tag,f in tests:
            n=len(f)-1
            if tag[0]=='res' or m==2:
                for k,v in enumerate(R.elementary(f,8),1):
                    idx=reg.add(v,k*n)
                    if idx:element.append((d,tag,k,idx))
            if m==2:
                rr,_=R.rem(f);idx=reg.add(rr[1],n-1)
                if idx:ordered.append((d,tag,idx))
        for i,(tag,f) in enumerate(tests):
            for t,g in tests[i+1:]:
                deg=len(f)+len(g)-2
                if deg>8:continue
                v,den=R.trace(multiply(f,g));idx=reg.add(v,deg)
                if idx:products.append((d,(tag,t),idx))
        if b0!=2:continue
        G=differential(p,1);v,s=R.trace(G);lowforms.append((('avgG',d),v,s*m))
        for i,x in enumerate(X):
            v,s=R.trace(secpol(p,x));lowforms.append((('secsite',d,i),v,s*m))
        if m==2:
            q,den=R.rem(p);v,s=pack(scale(q[1],R.c),den);lowforms.append((('secroot',d),v,s))
            q,den=R.rem(G);idx=reg.add(q[1],5)
            if idx:ordered.append((d,('full',1),idx))
    for i,(_,a,u) in enumerate(lowforms):
        for j in range(i+1,len(lowforms)):
            _,b,v=lowforms[j];k=reg.add(plus(scale(b,u),scale(a,-v)),6)
            if k:faces.append((i,j,k))
    return dim,reg,known,element,ordered,products,[a for a,_,_ in lowforms],faces
def constraints_trace(w,geom,pos):
    allowed=set(constraints(w,geom,pos))
    dim,reg,known,element,ordered,products,forms,faces=system(geom)
    rem={d:tuple(i for i,c in enumerate(w) if int(c)==d and i not in {pos[j] for j in known.get(d,[])}) for d in range(7)}
    def sign(j,k):return 0 if int(w[j])==k else (-1)**w[j+1:].count(str(k))
    @lru_cache(None)
    def values(d,tag):
        kind,k=tag
        if kind=='site':return tuple((a>pos[k])-(a<pos[k]) for a in rem[d])
        if kind=='full':return tuple(sign(a,k) for a in rem[d])
        return tuple((-1)**sum(x>a for x in rem[k]) for a in rem[d])
    def fixed(v):return v[0] if v and all(x==v[0] for x in v) else 0
    for d,tag,k,idx in element:
        t=values(d,tag);s=fixed([prod(p) for p in combinations(t,k)])
        if s:allowed.add(s*idx)
    for d,tag,idx in ordered:
        a,b=values(d,tag)
        if a*b<=0 and a!=b:allowed.add(idx*(1 if b>a else -1))
    for d,(f,g),idx in products:
        s=fixed([a*b for a,b in zip(values(d,f),values(d,g))])
        if s:allowed.add(s*idx)
    def sec(a,b):
        if a==b:return sign(a,1)
        return ((sign(b,0)>sign(a,0))-(sign(b,0)<sign(a,0)))*(1 if a<b else -1)
    def sense(tag):
        kind,*t=tag
        if kind=='ordinary':return sec(pos[t[0]],pos[t[1]])
        if kind=='avgG':return fixed([sign(i,1) for i in rem[t[0]]])
        if kind=='secroot':return sec(*rem[t[0]])
        return fixed([sec(pos[t[1]],i) for i in rem[t[0]]])
    sg=list(map(sense,forms))
    for i,j,k in faces:
        if sg[i]*sg[j]<0:allowed.add(k*(1 if sg[j]>sg[i] else -1))
    return allowed
