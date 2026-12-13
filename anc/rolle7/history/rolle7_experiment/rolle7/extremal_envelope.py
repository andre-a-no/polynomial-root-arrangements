"""Exact elimination of the three constants below a quartic derivative.

P''' has roots 0,a,a+b,a+b+c, with a,b,c>0.  P=H+A*x²/2+B*x+C.
Minimal dependencies of value/slope/curvature rows eliminate A,B,C.
Every accepted dependency has strictly positive signed multipliers on the
whole tail chamber.  Polynomial-cone certificates are checked over Q.
"""
from functools import lru_cache
from itertools import combinations, permutations
from fractions import Fraction as F
from . import primitive as p, polynomial_cone as pc, anchor_model as am

NV=3
signature=am.signature
reflected=am.reflected

def det(rows):
    n=len(rows);z=rows[0][0]*0
    for perm in permutations(range(n)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))
        v=rows[0][0]*0+sign
        for i,j in enumerate(perm):v*=rows[i][j]
        z+=v
    return z

def convert(q):
    d=q.to_dict()
    if any(m[3] for m in d):raise ValueError('Unevaluated coordinate')
    return p.primitive({tuple(int(i) for i in m[:3]):F(int(v.p),int(v.q)) for m,v in d.items()})

def proportional(q,r):
    if not q or not r:return None
    d=q.to_dict();e=r.to_dict()
    if d.keys()!=e.keys():return None
    m=next(iter(e));c=d[m]/e[m]
    return (1 if c>0 else -1) if q==c*r else None

@lru_cache(None)
def geometry():
    from flint import fmpq_mpoly_ctx
    ctx=fmpq_mpoly_ctx.get(('a','b','c','x'));a,b,c,x=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
    R=[zero,a,a+b,a+b+c];mu=sum(R,zero)/4;T=R+[mu]
    Q=one
    for r in R:Q*=x-r
    H=Q.integral('x').integral('x').integral('x')
    at=lambda f,t:f.compose(a,b,c,t)
    rows=[];offset=[]
    for t in T:
        rows.extend([(t*t/2,t,one),(t,one,zero),(one,zero,zero)])
        offset.extend([at(H,t),at(H.derivative('x'),t),at(H.derivative('x').derivative('x'),t)])
    circuits=[]
    for size in range(2,5):
        for support in combinations(range(15),size):
            rr=[rows[i] for i in support];weights=None
            for cols in combinations(range(3),size-1):
                w=[(-1)**i*det([[rr[j][k] for k in cols] for j in range(size) if j!=i]) for i in range(size)]
                if not any(w):continue
                if not all(w):break  # A proper subset is already a dependency.
                if any(sum((w[i]*rr[i][k] for i in range(size)),zero) for k in range(3)):break
                weights=w;break
            if weights is None:continue
            residual=sum((w*offset[i] for i,w in zip(support,weights)),zero)
            circuits.append((support,weights,residual))
    derivatives=[Q]
    for _ in range(3):derivatives.append(derivatives[-1].derivative('x'))
    return ctx,R,mu,rows,offset,circuits,derivatives

_factors={}
def factors(q):
    key=str(q)
    if key not in _factors:_factors[key]=q.factor()
    return _factors[key]

def irreducible_sign(f,tail):
    values=list(f.to_dict().values())
    if all(v>=0 for v in values):return 1
    if all(v<=0 for v in values):return -1
    _,R,mu,*_=geometry();mean=tail.index('3');positions=[i for i,c in enumerate(tail) if c=='0']
    for i,r in enumerate(R):
        sign=proportional(f,mu-r)
        if sign:return sign*(1 if mean>positions[i] else -1)
    return None

def sign_of(q,tail):
    if not q:return 0
    content,fac=factors(q);sign=1 if content>0 else -1
    for f,e in fac:
        s=irreducible_sign(f,tail)
        if s is None:return None
        sign*=s**e
    return sign

def reduce_positive(q,tail):
    if not q:return {}
    content,fac=factors(q);ctx,*_=geometry();out=ctx.constant(1 if content>0 else -1)
    for f,e in fac:
        s=irreducible_sign(f,tail)
        if s is None:out*=f**e
        else:out*=s**e
    return convert(out)

@lru_cache(maxsize=2048)
def constraints(tail,z):
    if len(z)!=15 or any(s not in(-1,1) for s in z):raise ValueError('Bad envelope signs')
    ctx,R,mu,rows,offset,circuits,D=geometry();pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(4)]
    B=[];names=[];seen=set()
    def add(q,name):
        reduced=reduce_positive(q,tail);key=tuple(sorted(reduced.items()))
        if key not in seen:seen.add(key);B.append(reduced);names.append(name)
    for n,(support,weights,residual) in enumerate(circuits):
        ss=[sign_of(w,tail) for w in weights]
        if any(s is None or s==0 for s in ss):continue
        orientation=ss[0]*z[support[0]]
        if all(s*z[i]==orientation for i,s in zip(support,ss)):add(orientation*residual,('circuit',n,orientation))
    for j in range(1,4):
        for i,t in enumerate(R):
            s=(-1)**sum(k>pos[0][i] for k in pos[j])
            add(s*D[j].compose(*ctx.gens()[:3],t),('tail_root',j,i))
    for j in range(3):
        s=(-1)**sum(k>pos[3][0] for k in pos[j]);add(s*D[j].compose(*ctx.gens()[:3],mu),('tail_mean',j))
    return B,names

def verify(key,cert):
    B,names=constraints(key[0],tuple(key[1]))
    if cert.get('kind')=='zero':
        if set(cert)!={'kind','index'} or type(cert['index'])is not int or not 0<=cert['index']<len(B) or B[cert['index']]:raise ValueError('False zero circuit')
        return
    pc.verify([],B,NV,cert)

def solve(key,degree=12,seconds=2):
    B,names=constraints(key[0],tuple(key[1]))
    for i,q in enumerate(B):
        if not q:return {'kind':'zero','index':i},0
    return pc.solve([],B,NV,degree,seconds)

if __name__=='__main__':
    print({'circuits':len(geometry()[5])},flush=True)
