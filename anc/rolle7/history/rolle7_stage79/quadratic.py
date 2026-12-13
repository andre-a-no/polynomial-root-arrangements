"""Exact cancellations at a quadratic irrational limiting polynomial."""
from math import isqrt, comb
from functools import lru_cache
from tangent import bern,subtract,multiply,derivative,signature,cluster_bounds,CLUSTER_BASIS,BASIS,bounds
from fractions import Fraction as Q
from math import lcm

def add(p,q):
    return subtract(p,[-a for a in q])

def times(d,x,y):
    a,b=x
    c,e=y
    return (add(multiply(a,c),[d*k for k in multiply(b,e)]),add(multiply(a,e),multiply(b,c)))

def jet(x,i):
    return tuple(derivative(p,i) for p in x)

def polynomial_bounds(d,p,a,b,S,degree):
    root=isqrt(d<<160)
    vals=[]
    for f in p:
        x,y=bern(f,a,b,S)
        factor=S**(degree-len(f))
        vals.append((factor*x,factor*y))
    (x,y),(s,t)=vals
    return (x<<80)+min(s*root,s*(root+1)), (y<<80)+max(t*root,t*(root+1))

@lru_cache(None)
def kernel(d,ref,i,j,basis):
    # Compute quotients in Q(sqrt(d)), then prove the cancellation by
    # multiplying back in the integer ring, independently of the gcd.
    import sympy as sp
    x=sp.Symbol('x')
    r=sp.sqrt(d)
    def as_poly(p):
        return sp.Poly(sum(c*x**n*m for m,row in zip((1,r),p) for n,c in enumerate(row)),x,extension=r)
    a,b=jet(ref,i),jet(ref,j)
    p,q=as_poly(a),as_poly(b)
    factor=sp.gcd(p,q)
    def as_pair(t):
        values=[sp.expand(z) for z in reversed(t.all_coeffs())]
        return ([Q(z.coeff(r,0)) for z in values],[Q(z.coeff(r)) for z in values])
    u,v=as_pair(p.exquo(factor)),as_pair(q.exquo(factor))
    den=lcm(*(c.denominator for row in u+v for c in row))
    u,v=[tuple([int(c*den) for c in row] for row in t) for t in (u,v)]
    assert times(d,u,b)==times(d,v,a)
    terms=[]
    for p in basis:
        terms.append(tuple(subtract(multiply(h,derivative(p,j)),multiply(g,derivative(p,i))) for h,g in zip(u,v)))
    return u,terms

def quadratic_rows(w,l,h,S,refdata):
    d,p,q=refdata
    assert type(d) is int and d>0 and isqrt(d)**2!=d
    assert all(type(c) is int for c in p+q)
    ref=(tuple(p),tuple(q))
    if len(p)==7:
        assert p[6]<0 and p[5]==0 and p[4]==-15*p[6] and len(q)<=4
        assert w.endswith('6543210')
        boxes=list(cluster_bounds(w,l,h,S))
        basis=CLUSTER_BASIS
    else:
        assert len(p)==8 and p[7]>0 and p[6]==0 and p[5]==-21*p[7] and len(q)<=5
        boxes=list(bounds(w,l,h,S))
        basis=BASIS
    rows=[]
    for k,(a,b) in enumerate(boxes):
        assert a<=b
        i=int(w[k])
        for j,s in enumerate(signature(w,k)[:7]):
            if not s:continue
            u,terms=kernel(d,ref,i,j,basis)
            x,y=polynomial_bounds(d,u,a,b,S,max(map(len,u)))
            if x<=0<=y:continue
            sign=s*(1 if x>0 else -1)
            deg=max(len(z) for pair in terms for z in pair)
            row=[]
            for pair in terms:
                lo,hi=polynomial_bounds(d,pair,a,b,S,deg)
                row.append((lo,hi) if sign>0 else (-hi,-lo))
            rows.append(row)
    if len(p)==7:rows.append([(0,0)]*4+[(1,1)])
    return rows
