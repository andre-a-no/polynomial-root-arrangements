"""Matched extreme stationary values with a common integration constant.

First/last roots of P' are 0,T. Four P''' roots lie strictly between them.
P=H-H'(T)*x²/(2T)+C. Thus all coefficients except C are exact functions
of five positive gaps, and C is eliminated by all opposite-sign heights.
"""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,polynomial_cone as pc,anchor_model as am
from .extremal_envelope import proportional
NV=5
signature=am.signature
reflected=am.reflected

def convert(q):
 d=q.to_dict()
 if any(m[5] for m in d):raise ValueError('Unevaluated coordinate')
 return p.primitive({tuple(int(i) for i in m[:5]):F(int(v.p),int(v.q)) for m,v in d.items()})

@lru_cache(None)
def geometry():
 from flint import fmpq_mpoly_ctx
 ctx=fmpq_mpoly_ctx.get(('a','b','c','d','e','x'));*G,x=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
 R=[];t=zero
 for g in G[:4]:t+=g;R.append(t)
 T=t+G[4];mu=sum(R,zero)/4;nodes=R+[mu];Q=one
 for r in R:Q*=x-r
 H=Q.integral('x').integral('x').integral('x');at=lambda f,t:f.compose(*G,t)
 A=-at(H.derivative('x'),T)/T;P=H+A*x*x/2;D=[P]
 for _ in range(6):D.append(D[-1].derivative('x'))
 assert at(D[1],zero)==0 and at(D[1],T)==0 and D[3]==Q
 inner=D[1]/(x*(x-T));B=[];names=[]
 def add(poly,name):B.append(poly);names.append(name)
 # Q=P' has 0,T as simple roots and is negative immediately to the right of 0.
 add(-A,('fixed',));add(at(D[2],T),('fixed',))
 for i,node in enumerate(nodes):
  add(at(inner,node),('slope',i)) # x(x-T)<0 at all five anchors.
  add(at(D[2],node),('curvature',i))
 heights=[at(P,t) for t in [zero]+nodes+[T]];points=[zero]+nodes+[T]
 for i in range(7):
  for j in range(i+1,7):
   span=points[j]-points[i]
   # Root anchors are ordered; mean order depends on tail. Squares at extrema
   # have fixed positive sign, including when a quartic marker crosses mean.
   power=3 if (i,j)==(0,6) else 2 if i==0 or j==6 else 1
   add((heights[j]-heights[i])/(span**power),('height',i,j,power))
 # Necessary alternating elementary coefficient signs for inner critical roots
 # in (0,T), at either endpoint; the omitted leading coefficient is positive.
 for side,poly in ((0,inner),(1,inner.compose(*G,T-x))):
  for k in range(4):
   terms={m[:-1]+(0,):v for m,v in poly.to_dict().items() if m[-1]==k}
   add((-1)**k*ctx.from_dict(terms),('fixed',))
 for j in range(1,4):
  for i,node in enumerate(R):add(at(D[3+j],node),('tail_root',j,i))
 for j in range(3):add(at(D[3+j],mu),('tail_mean',j))
 return ctx,R,T,mu,D,B,names

_factors={}
def factors(q):
 key=str(q)
 if key not in _factors:_factors[key]=q.factor()
 return _factors[key]

def irreducible_sign(f,tail):
 vals=list(f.to_dict().values())
 if all(v>=0 for v in vals):return 1
 if all(v<=0 for v in vals):return -1
 _,R,T,mu,*_=geometry();mean=tail.index('3');pos=[i for i,c in enumerate(tail) if c=='0']
 for i,r in enumerate(R):
  sign=proportional(f,mu-r)
  if sign:return sign*(1 if mean>pos[i] else -1)
 return None

def reduce_positive(q,tail):
 if not q:return {}
 content,fac=factors(q);ctx,*_=geometry();out=ctx.constant(1 if content>0 else -1)
 for f,e in fac:
  s=irreducible_sign(f,tail)
  if s is None:out*=f**e
  else:out*=s**e
 return convert(out)

@lru_cache(maxsize=1024)
def constraints(tail,z):
 if len(z)!=15 or any(s not in(-1,1) for s in z):raise ValueError('Bad paired-extrema signs')
 ctx,R,T,mu,D,base,names=geometry();pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(4)];height_signs=(1,)+tuple(z[3*i] for i in range(5))+(-1,)
 locations=(-1,)+tuple(pos[0])+tuple(pos[3])+(len(tail),);B=[];outnames=[];seen=set()
 for q,name in zip(base,names):
  kind=name[0];sign=1
  if kind=='slope':sign=-z[3*name[1]+1]
  elif kind=='curvature':sign=z[3*name[1]+2]
  elif kind=='height':
   i,j,power=name[1:]
   if height_signs[i]==height_signs[j]:continue
   sign=height_signs[j]
   if power%2:sign*=1 if locations[j]>locations[i] else -1
  elif kind=='tail_root':
   j,i=name[1:];sign=(-1)**sum(k>pos[0][i] for k in pos[j])
  elif kind=='tail_mean':sign=(-1)**sum(k>pos[3][0] for k in pos[name[1]])
  reduced=reduce_positive(sign*q,tail);key=tuple(sorted(reduced.items()))
  if key not in seen:seen.add(key);B.append(reduced);outnames.append(name)
 return B,outnames

def verify(key,cert):
 B,names=constraints(key[0],tuple(key[1]))
 if cert.get('kind')=='zero':
  if set(cert)!={'kind','index'} or type(cert['index'])is not int or not 0<=cert['index']<len(B) or B[cert['index']]:raise ValueError('False zero paired constraint')
  return
 pc.verify([],B,NV,cert)

def solve(key,degree=7,seconds=2):
 B,names=constraints(key[0],tuple(key[1]))
 for i,q in enumerate(B):
  if not q:return {'kind':'zero','index':i},0
 return pc.solve([],B,NV,degree,seconds)
