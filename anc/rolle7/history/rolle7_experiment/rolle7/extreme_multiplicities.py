"""Many-node Hermite signs with arbitrary multiplicities at BOTH extremes.

All interior nodes are simple. At the left extreme, all jet coefficients
have sign (-1)^(total multiplicity minus left multiplicity). At the right,
the coefficient of derivative j has sign (-1)^(right multiplicity-1-j).
Simple interior coefficients have sign (-1)^(multiplicity to their right).
"""
from functools import lru_cache
from itertools import combinations
from . import multinode_confluent as c,multinode as m,primitive as p,polynomial_cone as pc

@lru_cache(maxsize=8192)
def applicable(ordered_jets):
 out=[];n=len(ordered_jets)
 for r in range(3):
  for size in range(3,min(n,6-r)+1):
   for positions in combinations(range(n),size):
    for a in range(1,10-r-size):
     for b in range(1,9-r-size-a+2):
      total=size-2+a+b
      if a+b<4 or total>8-r:continue
      signs=[]
      signs.extend((-1)**(total-a)*ordered_jets[positions[0]][r+j] for j in range(a))
      for i,node in enumerate(positions[1:-1],1):signs.append((-1)**(size-2-i+b)*ordered_jets[node][r])
      signs.extend((-1)**(b-1-j)*ordered_jets[positions[-1]][r+j] for j in range(b))
      nonzero=set(signs)-{0}
      if len(nonzero)<=1:out.append((r,positions,a,b,next(iter(nonzero)) if nonzero else 0))
 return tuple(out)

def specifications(mode,key):
 geometry,(jets,order)=c.unpack(mode,key);ordered=c.ordered_nodes(jets,order)
 for r,positions,a,b,sign in applicable(tuple(jets[i] for i in ordered)):
  nodes=tuple(ordered[i] for i in positions);multiset=tuple(sorted((nodes[0],)*a+nodes[1:-1]+(nodes[-1],)*b))
  yield r,multiset,sign

def constraints(mode,key,original=False):
 E,B=c.constraints(mode,key,original=original);E=list(E);B=list(B);seenE={m.eqtag(q) for q in E};seenB={tuple(sorted(q.items())) for q in B};geometry,_=c.unpack(mode,key)
 for r,multiset,sign in specifications(mode,key):
  q=c.difference(mode,geometry,r,multiset)
  if sign==0:
   tag=m.eqtag(q)
   if q and tag not in seenE:seenE.add(tag);E.append(q)
  else:
   q=p.scale(q,sign);tag=tuple(sorted(q.items()))
   if tag not in seenB:seenB.add(tag);B.append(q)
 return E,B

def verify(mode,key,certificate):pc.verify(*constraints(mode,key,original=True),c.nv(mode),certificate)
