"""Interior doubled nodes are safe when the corresponding function value is zero.

The unknown-sign value coefficient is multiplied by zero. The derivative
coefficient has sign (-1)^(total multiplicity to the right). Multiple such
interior nodes may be used jointly, with optional doubled extreme nodes.
"""
from functools import lru_cache
from itertools import combinations
from . import extreme_multiplicities as ext,multinode_confluent as c,multinode as m,primitive as p,polynomial_cone as pc

@lru_cache(maxsize=8192)
def applicable(jets):
 out=[];n=len(jets)
 for r in (1,2):
  for size in range(3,min(n,7-r)+1):
   for positions in combinations(range(n),size):
    eligible=[i for i,node in enumerate(positions) if i in (0,size-1) or jets[node][r]==0]
    for count in range(1,min(len(eligible),8-r-size)+1):
     for repeated in combinations(eligible,count):
      if not any(0<i<size-1 for i in repeated):continue
      mult=[1+int(i in repeated) for i in range(size)];signs=[]
      for i,node in enumerate(positions):
       A=(-1)**sum(mult[i+1:])
       if mult[i]==1:signs.append(A*jets[node][r])
       else:
        if i==0:signs.append(A*jets[node][r])
        elif i==size-1:signs.append(-A*jets[node][r])
        else:assert jets[node][r]==0
        signs.append(A*jets[node][r+1])
      nonzero=set(signs)-{0}
      if len(nonzero)<=1:out.append((r,positions,tuple(mult),next(iter(nonzero)) if nonzero else 0))
 return tuple(out)

def specifications(mode,key):
 geometry,(jets,order)=c.unpack(mode,key);ordered=c.ordered_nodes(jets,order)
 for r,positions,mult,sign in applicable(tuple(jets[i] for i in ordered)):
  nodes=tuple(sorted(node for pos,count in zip(positions,mult) for node in [ordered[pos]]*count));yield r,nodes,sign

def constraints(mode,key,original=False):
 E,B=ext.constraints(mode,key,original);E=list(E);B=list(B);seenE={m.eqtag(q) for q in E};seenB={tuple(sorted(q.items())) for q in B};geometry,_=c.unpack(mode,key)
 for r,nodes,sign in specifications(mode,key):
  q=c.difference(mode,geometry,r,nodes)
  if not sign:
   tag=m.eqtag(q)
   if q and tag not in seenE:seenE.add(tag);E.append(q)
  else:
   q=p.scale(q,sign);tag=tuple(sorted(q.items()))
   if tag not in seenB:seenB.add(tag);B.append(q)
 return E,B

def verify(mode,key,certificate):pc.verify(*constraints(mode,key,original=True),c.nv(mode),certificate)
