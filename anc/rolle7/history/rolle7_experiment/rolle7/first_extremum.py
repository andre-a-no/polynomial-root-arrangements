"""First-maximum envelopes: exact transfer of the extreme-value mechanism.

Translate the first root of P' to 0.  The four roots of P''' are positive;
write them a,a+b,a+b+c,a+b+c+d.  Integrating from 0 gives
P=H+A*x²/2+C, A<0<C.  Eliminate A,C using all minimal row dependencies.
"""
from functools import lru_cache
from itertools import combinations
from fractions import Fraction as F
from . import primitive as p, polynomial_cone as pc, anchor_model as am
from .extremal_envelope import det,proportional
NV=4
signature=am.signature
reflected=am.reflected

def convert(q):
 d=q.to_dict()
 if any(m[4] for m in d):raise ValueError('Unevaluated coordinate')
 return p.primitive({tuple(int(i) for i in m[:4]):F(int(v.p),int(v.q)) for m,v in d.items()})

@lru_cache(None)
def geometry():
 from flint import fmpq_mpoly_ctx
 ctx=fmpq_mpoly_ctx.get(('a','b','c','d','x'));*G,x=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
 R=[];t=zero
 for g in G:t+=g;R.append(t)
 mu=sum(R,zero)/4;T=R+[mu];Q=one
 for r in R:Q*=x-r
 H=Q.integral('x').integral('x').integral('x');at=lambda f,t:f.compose(*G,t)
 rows=[];offset=[]
 for t in T:
  rows.extend([(t*t/2,one),(t,zero),(one,zero)])
  offset.extend([at(H,t),at(H.derivative('x'),t),at(H.derivative('x').derivative('x'),t)])
 rows.extend([(zero,one),(one,zero)]);offset.extend([zero,zero]) # C>0; A<0.
 circuits=[]
 for size in (2,3):
  for support in combinations(range(17),size):
   rr=[rows[i] for i in support];weights=None
   for cols in combinations(range(2),size-1):
    w=[(-1)**i*det([[rr[j][k] for k in cols] for j in range(size) if j!=i]) for i in range(size)]
    if not any(w):continue
    if not all(w):break
    if any(sum((w[i]*rr[i][k] for i in range(size)),zero) for k in range(2)):break
    weights=w;break
   if weights is not None:circuits.append((support,weights,sum((w*offset[i] for i,w in zip(support,weights)),zero)))
 D=[Q]
 for _ in range(3):D.append(D[-1].derivative('x'))
 return ctx,R,mu,rows,offset,circuits,D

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
 if len(z)!=15 or any(s not in(-1,1) for s in z):raise ValueError('Bad extremum signs')
 z=tuple(z)+(1,-1);ctx,R,mu,rows,offset,circuits,D=geometry();G=ctx.gens()[:4]
 pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(4)];B=[];names=[];seen=set()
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
   s=(-1)**sum(k>pos[0][i] for k in pos[j]);add(s*D[j].compose(*G,t),('tail_root',j,i))
 for j in range(3):
  s=(-1)**sum(k>pos[3][0] for k in pos[j]);add(s*D[j].compose(*G,mu),('tail_mean',j))
 return B,names

def verify(key,cert):
 B,names=constraints(key[0],tuple(key[1]))
 if cert.get('kind')=='zero':
  if set(cert)!={'kind','index'} or type(cert['index'])is not int or not 0<=cert['index']<len(B) or B[cert['index']]:raise ValueError('False zero circuit')
  return
 pc.verify([],B,NV,cert)

def solve(key,degree=9,seconds=2):
 B,names=constraints(key[0],tuple(key[1]))
 for i,q in enumerate(B):
  if not q:return {'kind':'zero','index':i},0
 return pc.solve([],B,NV,degree,seconds)
