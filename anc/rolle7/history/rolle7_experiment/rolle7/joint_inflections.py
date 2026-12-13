"""Three independently moving roots of P''=Q' in a common eight-gap model."""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,polynomial_cone
NV=8

def signatures(word):
 from itertools import combinations
 tail,ms=p.signature(word);signs=[(-1)**word[i+1:].count('0') for i,c in enumerate(word) if c=='2']
 return [(tail,ms,*indices,*[signs[i] for i in indices]) for indices in combinations(range(5),3)]
def reflected(k):return(k[0][::-1],-k[1],4-k[4],4-k[3],4-k[2],-k[7],-k[6],-k[5])

@lru_cache(None)
def model(indices):
 from flint import fmpq_mpoly_ctx
 ctx=fmpq_mpoly_ctx.get(tuple('g'+str(i) for i in range(NV))+('x',));*G,x=ctx.gens();zero=ctx.constant(0)
 def at(poly,t):return poly.compose(*G,t)
 def convert(poly):
  values=poly.to_dict()
  if any(m[-1] for m in values):raise ValueError('Unexpected x dependence')
  return p.primitive({tuple(int(i) for i in m[:-1]):F(int(c.p),int(c.q)) for m,c in values.items()})
 events=[]
 for i in range(6):
  events.append(('root',i))
  for k,interval in enumerate(indices):
   if interval==i:events.append(('marker',k))
 coordinates=[zero]
 for g in G:coordinates.append(coordinates[-1]+g)
 R=[None]*6;T=[None]*3
 for (kind,i),value in zip(events,coordinates):
  if kind=='root':R[i]=value
  else:T[i]=value
 mu=sum(R,zero)/6;Q=ctx.constant(1)
 for r in R:Q*=x-r
 D=[Q]
 for _ in range(5):D.append(D[-1].derivative('x'))
 ant=Q.integral('x');H=[at(ant,r) for r in R];hm=at(ant,mu);ht=[at(ant,t) for t in T]
 E=[convert(at(D[1],t)) for t in T];B=[];names=[]
 def append(poly,name):B.append(convert(poly));names.append(name)
 for i in(0,2,4):
  for j in(1,3,5):
   if abs(i-j)!=1:append((H[i]-H[j])/(R[max(i,j)]-R[min(i,j)])**3,('critical',i,j))
 for j in range(2,6):
  for i,r in enumerate(R):append(at(D[j],r),('root_sign',j,i))
 for j in range(5):append(at(D[j],mu),('mean_sign',j))
 for i,r in enumerate(R):append(mu-r,('mean_position',i));append((hm-H[i])/(mu-r)**2,('mean_height',i))
 for idx,t in enumerate(T):
  for i,r in enumerate(R):append(t-r,('marker_position',idx,i));append((ht[idx]-H[i])/(t-r)**2,('marker_height',idx,i))
  for j in range(6):
   if j!=1:append(at(D[j],t),('marker_sign',idx,j))
  append(t-mu,('marker_mean_position',idx));append((ht[idx]-hm)/(t-mu),('marker_mean_height',idx))
 for i in range(3):
  for j in range(i+1,3):append((ht[j]-ht[i])/(T[j]-T[i]),('marker_pair',i,j))
 return E,B,names

def constraints(key):
 tail,ms,*rest=key;indices=tuple(rest[:3]);zs=rest[3:]
 if len(key)!=8 or not(0<=indices[0]<indices[1]<indices[2]<5) or any(s not in(-1,1) for s in (ms,*zs)):raise ValueError('Invalid three-inflection signature')
 pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(6)];marks=[pos[1][i] for i in indices];mu=pos[5][0];E,B,names=model(indices);out=[]
 for q,name in zip(B,names):
  kind=name[0];s=1
  if kind=='root_sign':j,i=name[1:];s=(-1)**sum(r>pos[0][i] for r in pos[j])
  elif kind=='mean_sign':s=(-1)**sum(r>mu for r in pos[name[1]])
  elif kind=='mean_position':s=1 if mu>pos[0][name[1]] else -1
  elif kind=='mean_height':
   i=name[1];s=ms
   if(s==1 and i%2==0) or(s==-1 and i%2==1):continue
  elif kind=='marker_position':idx,i=name[1:];s=1 if marks[idx]>pos[0][i] else -1
  elif kind=='marker_height':
   idx,i=name[1:];s=zs[idx]
   if(s==1 and i%2==0) or(s==-1 and i%2==1):continue
  elif kind=='marker_sign':idx,j=name[1:];s=(-1)**sum(r>marks[idx] for r in pos[j])
  elif kind=='marker_mean_position':s=1 if marks[name[1]]>mu else -1
  elif kind=='marker_mean_height':
   idx=name[1]
   if zs[idx]==ms:continue
   s=zs[idx]*(1 if marks[idx]>mu else -1)
  elif kind=='marker_pair':
   i,j=name[1:]
   if zs[i]==zs[j]:continue
   s=zs[j]
  out.append(p.scale(q,s))
 return E,out

def verify(key,cert):polynomial_cone.verify(*constraints(key),NV,cert)
def solve(key,degree=6,seconds=8):
 import numpy as np
 from .scaled_primitive import numerical_roots
 r=numerical_roots(key[0]);roots=np.sort(np.roots(np.polyder(np.poly(r))).real);gaps=np.diff(np.sort(np.r_[r,roots[list(key[2:5])]]));scales=np.sqrt(np.maximum(gaps,1e-15))
 return polynomial_cone.solve(*constraints(key),NV,degree,seconds,scales=scales)
