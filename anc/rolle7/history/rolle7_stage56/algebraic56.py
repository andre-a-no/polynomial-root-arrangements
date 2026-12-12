"""Affine remainders at both roots of an implicit quadratic; bounds on the common slope."""
from trace56 import *
from checkcone55 import basis
import numpy as np
@lru_cache(maxsize=3)
def system_a(geom):
    n,one,X,known,p=primitives(geom);assert geom[-1][0]==2
    reg=Registry(n);plain=[];family=[];levels=[];roots={}
    for d in range(2,7):
        a=differential(p,d);H,B=quotient(a,[X[i] for i in known.get(d,[])],one)
        assert multiply(H,B)==a
        if len(B)>=2:roots[d]=primitive_poly(B)
    for i,j in combinations_with_replacement(range(len(X)),2):
        f=secpol(p,X[i]);v={}
        for c in f[::-1]:v=plus(times(v,X[j]),c)
        levels.append((('ordinary',i,j),v,1))
    for d,A in roots.items():
        if len(A)!=3:continue
        R=Roots(A,one);tests=[(('site',i),[scale(x,-1),one]) for i,x in enumerate(X)]+[(('res',k),B) for k,B in roots.items() if k!=d]
        def endpoints(f):
            r,den=R.rem(f);b,a=r[0],scale(r[1],R.c)
            # Include the midpoint as index -1 followed by every physical site.
            mean,mm=R.trace(f)
            return [pack(mean,2*mm)]+[pack(plus(times(a,t),b),den) for t in X]
        for tag,f in tests:
            for j,(v,den) in enumerate(endpoints(f),-1):
                k=reg.add(v,len(f)-1)
                if k:plain.append((d,tag,j,k))
        fs=[(('G',),differential(p,1))]+[(('S',i),secpol(p,t)) for i,t in enumerate(X)]
        reps=[]
        for tag,f in fs:
            r,s=R.rem(f);a,b=r[1],r[0]
            reps.append((tag,a,b,s))
            for j,(v,den) in enumerate(endpoints(f),-1):levels.append((('bound',d,tag,j),v,den))
        # Fixed secant joining the two unselected roots.
        r,s=R.rem(p);v,den=pack(scale(r[1],R.c),s);levels.append((('pair',d),v,den))
        # At either end, compare two functions constrained by the same alpha.
        # The second value is taken at the same or at the conjugate root.
        for i,(tag,a,b,s) in enumerate(reps):
            for j,(tag2,c,e,u) in enumerate(reps):
                for flip in (False,True):
                    if (not flip and i>=j) or (flip and i>j):continue
                    aa,bb=(scale(c,-1),plus(e,scale(times(c,R.a[1]),-1))) if flip else (c,e)
                    v=plus(scale(aa,s),scale(a,-u));z=plus(scale(bb,s),scale(b,-u))
                    # Difference is v*y+z, y=c*x with a positive scale.
                    slope=reg.add(v,5);mid=reg.add(plus(scale(z,2),scale(times(v,R.a[1]),-1)),6)
                    at=[reg.add(plus(times(scale(v,R.c),x),z),6) for x in X]
                    family.append((d,tag,tag2,flip,slope,mid,tuple(at)))
    return n,reg,known,plain,family,levels
def context(w,geom,pos):
    n,reg,known,plain,relations,L=system_a(geom)
    rem={d:tuple(i for i,c in enumerate(w) if int(c)==d and i not in {pos[j] for j in known.get(d,[])}) for d in range(7)}
    def sign(i,d):return 0 if int(w[i])==d else (-1)**w[i+1:].count(str(d))
    def sec(a,b):
        if a==b:return sign(a,1)
        s,t=sign(a,0),sign(b,0);return ((t>s)-(t<s))*(1 if a<b else -1)
    @lru_cache(None)
    def bounds(d,tag):
        if tag[0]=='G':return tuple(sign(x,1) for x in rem[d])
        return tuple(sec(x,pos[tag[1]]) for x in rem[d])
    def interp(d,sg,j):
        a,b=sg
        if not a or not b:return 0
        left,right=rem[d]
        if j==-1:return a if a==b else 0
        t=pos[j]
        if t==left:return a
        if t==right:return b
        if left<t<right:return a if a==b else 0
        return (a if t<left else b) if a==-b else 0
    out=set()
    for d,tag,j,k in plain:
        z=rem[d];kind,t=tag
        s=tuple((a>pos[t])-(a<pos[t]) for a in z) if kind=='site' else tuple((-1)**sum(i>a for i in rem[t]) for a in z)
        v=interp(d,s,j)
        if v:out.add(v*k)
    for d,f,g,flip,slope,mid,at in relations:
        s=bounds(d,f);t=bounds(d,g);t=t[::-1] if flip else t
        vals=[b if a*b<0 else 0 for a,b in zip(s,t)]
        if vals[0]*vals[1]<0 and slope:out.add(vals[1]*slope)
        for j,k in enumerate([mid,*at],-1):
            v=interp(d,vals,j)
            if k and v:out.add(k*v)
    sg=[]
    for tag,v,den in L:
        if tag[0]=='ordinary':sg.append(sec(pos[tag[1]],pos[tag[2]]))
        elif tag[0]=='pair':sg.append(sec(*rem[tag[1]]))
        else:sg.append(interp(tag[1],bounds(tag[1],tag[2]),tag[3]))
    return out,np.array(sg)
@lru_cache(maxsize=3)
def scores(geom):
    n,reg,known,plain,relations,lev=system_a(geom);r=np.random.default_rng(56891);ex=basis(n,6)[0]
    pts=np.exp(r.uniform(-2.5,2.5,(75,n)));pts[0]=1;pts/=pts.sum(1,keepdims=True)
    M=np.array([np.prod(pts**np.array(e),axis=1) for e in ex]);return np.array([[v.get(e,0)/den for e in ex] for _,v,den in lev])@M
def candidates(geom,sg):
    a=np.flatnonzero(sg<0);b=np.flatnonzero(sg>0);S=scores(geom)
    if not len(a) or not len(b):return []
    lo=a[np.argmax(S[a],axis=0)];hi=b[np.argmin(S[b],axis=0)];idx=np.arange(len(lo));sel=S[lo,idx]>=S[hi,idx]
    return set(zip(map(int,lo[sel]),map(int,hi[sel])))
def difference(geom,lo,hi):
    levels=system_a(geom)[-1];_,a,x=levels[lo];_,b,y=levels[hi]
    return plus(scale(b,x),scale(a,-y))
