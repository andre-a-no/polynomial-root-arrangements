"""Fast exact FLINT construction of the joint-cubic polynomial model.

Returns precisely the dictionaries and row order of joint_cubic.model_slow.
"""
from fractions import Fraction as F
from functools import lru_cache
from .primitive import primitive

@lru_cache(None)
def build(left_gap,right_gap):
 from flint import fmpq_mpoly_ctx
 ctx=fmpq_mpoly_ctx.get(tuple('g'+str(i) for i in range(7))+('x',));*G,x=ctx.gens();zero=ctx.constant(0)
 def coeff(poly,k):return ctx.from_dict({m[:-1]+(0,):c for m,c in poly.to_dict().items() if m[-1]==k})
 def at(poly,t):return poly.compose(*G,t)
 def convert(poly):
  d=poly.to_dict()
  if any(m[-1] for m in d):raise ValueError('Unexpected x dependence')
  return primitive({tuple(int(i) for i in m[:-1]):F(int(c.p),int(c.q)) for m,c in d.items()})
 events=[]
 for i in range(6):
  events.append(('root',i))
  if i==left_gap:events.append(('marker',0))
  if i==right_gap:events.append(('marker',2))
 coords=[zero]
 for g in G:coords.append(coords[-1]+g)
 R=[None]*6;T=[None]*3
 for (kind,i),v in zip(events,coords):
  if kind=='root':R[i]=v
  else:T[i]=v
 mu=sum(R,zero)/6;T[1]=3*mu-T[0]-T[2];Q=ctx.constant(1)
 for r in R:Q*=x-r
 D=[Q]
 for _ in range(5):D.append(D[-1].derivative('x'))
 ant=Q.integral('x');H=[at(ant,r) for r in R];hm=at(ant,mu);ht=[at(ant,t) for t in T]
 e2=sum((T[i]*T[j] for i in range(3) for j in range(i+1,3)),zero)-coeff(D[3],1)/120;e3=T[0]*T[1]*T[2]+coeff(D[3],0)/120
 if D[3]/120!=(x-T[0])*(x-T[1])*(x-T[2])-e2*x+e3:raise ValueError('Cubic Vieta coefficient identity')
 E=[convert(e2),convert(e3)];B=[];names=[]
 def append(poly,name):B.append(convert(poly));names.append(name)
 for i in(0,2,4):
  for j in(1,3,5):
   if abs(i-j)==1:continue
   append((H[i]-H[j])/(R[max(i,j)]-R[min(i,j)])**3,('critical',i,j))
 for j in range(2,6):
  for i,r in enumerate(R):append(at(D[j],r),('root_sign',j,i))
 for j in range(5):append(at(D[j],mu),('mean_sign',j))
 for i,r in enumerate(R):append(mu-r,('mean_position',i));append((hm-H[i])/(mu-r)**2,('mean_height',i))
 for idx,t in enumerate(T):
  for i,r in enumerate(R):append(t-r,('marker_position',idx,i));append((ht[idx]-H[i])/(t-r)**2,('marker_height',idx,i))
  for j in range(6):
   if j!=3:append(at(D[j],t),('marker_sign',idx,j))
  append(t-mu,('marker_mean_position',idx));append((ht[idx]-hm)/(t-mu),('marker_mean_height',idx))
 for i in range(2):append(T[i+1]-T[i],('marker_order',i))
 for i in range(3):
  for j in range(i+1,3):append((ht[j]-ht[i])/(T[j]-T[i]),('marker_pair',i,j))
 for j,f in enumerate((ant,*D[:3])):
  rem=f
  for k in range(f.degrees()[-1],2,-1):rem-=coeff(rem,k)*x**(k-3)*D[3]/120
  if rem.degrees()[-1]>2:raise ValueError('Quadratic remainder degree')
  append(coeff(rem,2),('curvature',j))
 return E,B,names
