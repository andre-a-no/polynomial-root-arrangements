"""Many-node divided differences with one doubled extreme node.

Every jet coefficient has an order-determined sign for an extreme doubled
node. No such fixed-sign assertion is made for an interior doubled node.
"""
from functools import lru_cache
from itertools import combinations
from fractions import Fraction
from math import factorial
from . import multinode as m,jet_hermite as h,three_markers as three,primitive as p,polynomial_cone as pc
def nv(mode):return 8 if mode=='three' else h.module(mode).NV
def unpack(mode,key):
 if mode=='three':key=three.freeze(key);return three.geometry_key(key),three.jets_and_order(key)
 _,_,markers,first=h.unpack(mode,key);return (tuple(v[2] for v in markers),first),h.jets_and_order(mode,key)
@lru_cache(maxsize=4096)
def difference(mode,geometry,r,multiset):
 order=len(multiset)-1;degree=7-r-order
 if degree<0 or r+order<3:raise ValueError('Invalid divided difference')
 ctx,coeff,nodes=(three.geometry if mode=='three' else h.geometry)(*geometry)
 complete=[ctx.constant(1)]+[ctx.constant(0) for _ in range(degree)]
 for i in multiset:
  for d in range(1,degree+1):complete[d]+=nodes[i]*complete[d-1]
 value=sum(((factorial(l+r)//factorial(l))*coeff[l+r]*complete[l-order] for l in range(order,8-r)),ctx.constant(0))
 raw=p.primitive({tuple(int(v) for v in mon[:-1]):Fraction(int(c.p),int(c.q)) for mon,c in value.to_dict().items()})
 if raw:
  common=tuple(min(mon[i] for mon in raw) for i in range(nv(mode)));raw={tuple(a-b for a,b in zip(mon,common)):c for mon,c in raw.items()}
 return raw
def ordered_nodes(jets,order):
 ranks=[0]*len(jets)
 for i in range(len(jets)):
  for j in range(i+1,len(jets)):ranks[j if order(i,j)>0 else i]+=1
 if sorted(ranks)!=list(range(len(jets))):raise ValueError('Invalid node order')
 return tuple(sorted(range(len(jets)),key=lambda i:ranks[i]))
@lru_cache(maxsize=32768)
def applicable(values,derivatives,max_size):
 out=[]
 for size in range(3,max_size+1):
  for subset in combinations(range(len(values)),size):
   for doubled in (0,size-1):
    signs=[]
    for i,node in enumerate(subset):
     if doubled==0:coefficient=(-1)**(size-1 if i==0 else size-1-i)
     else:coefficient=-1 if i==size-1 else (-1)**(size-i)
     signs.append(coefficient*values[node])
    signs.append(((-1)**(size-1) if doubled==0 else 1)*derivatives[subset[doubled]])
    nonzero=set(signs)-{0}
    if len(nonzero)<=1:out.append((subset,doubled,next(iter(nonzero)) if nonzero else 0))
 return tuple(out)
def specifications(mode,key):
 geometry,(jets,order)=unpack(mode,key);ordered=ordered_nodes(jets,order)
 for r in range(3):
  values=tuple(jets[i][r] for i in ordered)
  if mode=='three':
   for positions,sign in m.applicable(values,max(3,4-r),min(len(jets),8-r)):
    yield r,tuple(sorted(ordered[i] for i in positions)),sign,'simple'
  derivatives=tuple(jets[i][r+1] for i in ordered)
  for positions,doubled,sign in applicable(values,derivatives,min(len(jets),7-r)):
   nodes=tuple(ordered[i] for i in positions);yield r,tuple(sorted(nodes+(nodes[doubled],))),sign,'confluent'
def constraints(mode,key,original=False):
 E,B=three.constraints(key) if mode=='three' else m.constraints(mode,key,original=original)
 E=list(E);B=list(B);seenE={m.eqtag(q) for q in E};seenB={tuple(sorted(q.items())) for q in B};geometry,_=unpack(mode,key)
 for r,multiset,sign,kind in specifications(mode,key):
  q=difference(mode,geometry,r,multiset)
  if sign==0:
   tag=m.eqtag(q)
   if q and tag not in seenE:seenE.add(tag);E.append(q)
  else:
   q=p.scale(q,sign);tag=tuple(sorted(q.items()))
   if tag not in seenB:seenB.add(tag);B.append(q)
 return E,B
def verify(mode,key,cert):pc.verify(*constraints(mode,key,original=True),nv(mode),cert)
def solve(mode,key,degree=4,seconds=.3,primal=False):
 E,B=constraints(mode,key)
 for i,q in enumerate(B):
  if not q:
   cert={'degree':0,'terms':[['B',i+1,[0]*nv(mode),1]]};verify(mode,key,cert);return cert,0
 cert,status=(pc.solve_primal if primal else pc.solve)(E,m.numerical_inequalities(B),nv(mode),degree,seconds)
 if cert:verify(mode,key,cert)
 return cert,status
