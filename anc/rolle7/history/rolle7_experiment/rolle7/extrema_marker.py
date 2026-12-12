"""One additional moving marker coupled to both extreme stationary values.

This refines stage-seven classes by a specified root of P',P'',P^(4),P^(5),
its position, and every other derivative sign there. All constraints use
one common polynomial; only C is eliminated by pairwise height comparisons.
"""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,polynomial_cone as pc,anchor_model as am
NV=6
TYPES=tuple((j,i) for j in (1,2,4,5) for i in range(7-j) if j!=1 or i not in (0,5))

def signatures(word,types=TYPES):
 tail,z=am.signature(word);pos=[[i for i,c in enumerate(word) if c==str(j)] for j in range(7)];mu=pos[6][0];out=[]
 for j,i in types:
  t=pos[j][i];gap=sum(r<t for r in pos[3]);side=1 if t>mu else -1
  signs=tuple(0 if k==j else (-1)**sum(r>t for r in pos[k]) for k in range(7))
  out.append((tail,z,j,i,gap,side,signs))
 return out

def reflected(key):
 tail,z,j,i,gap,side,signs=key;t,zz=am.reflected((tail,z))
 return t,zz,j,6-j-i,4-gap,-side,tuple((-1)**(k+1)*v for k,v in enumerate(signs))

def freeze(key):return key[0],tuple(key[1]),*key[2:6],tuple(key[6])
def canon(key):
 k=freeze(key);return min(k,reflected(k))

def convert(poly):
 d=poly.to_dict()
 if any(m[-1] for m in d):raise ValueError('Unevaluated x')
 out=p.primitive({tuple(int(i) for i in m[:-1]):F(int(c.p),int(c.q)) for m,c in d.items()})
 if out:
  common=tuple(min(m[i] for m in out) for i in range(NV))
  out={tuple(a-b for a,b in zip(m,common)):v for m,v in out.items()}
 return out

@lru_cache(maxsize=5)
def model(gap):
 if gap not in range(5):raise ValueError('Invalid marker gap')
 from flint import fmpq_mpoly_ctx
 ctx=fmpq_mpoly_ctx.get(tuple('g'+str(i) for i in range(NV))+('x',));*G,x=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
 labels=[('end',0)]
 for k in range(5):
  if k==gap:labels.append(('marker',0))
  labels.append(('root',k) if k<4 else ('end',1))
 coords=[zero]
 for g in G:coords.append(coords[-1]+g)
 R=[None]*4;t=T=None
 for (kind,k),v in zip(labels,coords):
  if kind=='root':R[k]=v
  elif kind=='marker':t=v
  elif k==1:T=v
 mu=sum(R,zero)/4;Q=one
 for r in R:Q*=x-r
 H=Q.integral('x').integral('x').integral('x');at=lambda f,t:f.compose(*G,t)
 A=-at(H.derivative('x'),T)/T;P=H+A*x*x/2;D=[P]
 for _ in range(6):D.append(D[-1].derivative('x'))
 assert at(D[1],zero)==0 and at(D[1],T)==0 and D[3]==Q
 inner=D[1]/(x*(x-T));B=[];names=[]
 def add(q,name):B.append(convert(q));names.append(name)
 add(-A,('fixed',));add(at(D[2],T),('fixed',))
 nodes=R+[mu,t]
 for i,node in enumerate(nodes):
  add(at(inner,node),('slope',i));add(at(D[2],node),('curvature',i))
 for k in range(3,7):add(at(D[k],t),('marker_derivative',k))
 add(t-mu,('marker_mean',))
 heights=[at(P,v) for v in [zero]+nodes+[T]];points=[zero]+nodes+[T]
 for i in range(8):
  for j in range(i+1,8):
   power=3 if (i,j)==(0,7) else 2 if i==0 or j==7 else 1
   add((heights[j]-heights[i])/(points[j]-points[i])**power,('height',i,j,power))
 for poly in (inner,inner.compose(*G,T-x)):
  for k in range(4):
   terms={m[:-1]+(0,):v for m,v in poly.to_dict().items() if m[-1]==k}
   add((-1)**k*ctx.from_dict(terms),('fixed',))
 for j in range(1,4):
  for i,node in enumerate(R):add(at(D[3+j],node),('tail_root',j,i))
 for j in range(3):add(at(D[3+j],mu),('tail_mean',j))
 return B,names

def constraints(key):
 tail,z,j,index,gap,side,sg=freeze(key)
 if (j,index) not in TYPES or len(z)!=15 or any(s not in(-1,1) for s in z) or len(sg)!=7 or sg[j]!=0 or any(s not in(-1,1) for k,s in enumerate(sg) if k!=j) or side not in(-1,1):raise ValueError('Invalid marker key')
 base,names=model(gap);pos=[[i for i,c in enumerate(tail) if c==str(k)] for k in range(4)];mean=pos[3][0]
 # Locations need only comparisons; t lies in its prescribed quartic gap,
 # while its order relative to the mean is separately supplied by side.
 height_signs=(1,)+tuple(z[3*i] for i in range(5))+(sg[0],-1)
 def right_after_left(i,k):
  if i==0 or k==7:return 1
  if k==6:
   if i==5:return side
   return 1 if gap>=i else -1
  if k==5:return 1 if mean>pos[0][i-1] else -1
  return 1
 E=[];B=[];seen=set()
 for q,name in zip(base,names):
  kind=name[0];sign=1;eq=False
  if kind in('slope','curvature'):
   node=name[1];order=1 if kind=='slope' else 2
   if node==5 and j==order:eq=True
   sign=(sg[order] if node==5 else z[3*node+order])*(-1 if order==1 else 1)
  elif kind=='marker_derivative':
   order=name[1];eq=order==j;sign=sg[order]
  elif kind=='marker_mean':sign=side
  elif kind=='height':
   i,k,power=name[1:]
   if height_signs[i]==height_signs[k]:continue
   sign=height_signs[k]*(right_after_left(i,k) if power%2 else 1)
  elif kind=='tail_root':
   order,i=name[1:];sign=(-1)**sum(r>pos[0][i] for r in pos[order])
  elif kind=='tail_mean':sign=(-1)**sum(r>mean for r in pos[name[1]])
  if eq:E.append(q);continue
  q=p.scale(q,sign);tag=tuple(sorted(q.items()))
  if tag not in seen:seen.add(tag);B.append(q)
 if len(E)!=1:raise ValueError('Missing marker equation')
 return E,B

def verify(key,certificate):pc.verify(*constraints(key),NV,certificate)
def solve(key,degree=6,seconds=1,primal=False):
 return (pc.solve_primal if primal else pc.solve)(*constraints(key),NV,degree,seconds)
