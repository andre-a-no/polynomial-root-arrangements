"""Same exact bounds as stage15, with shared monomial evaluation and resume.

No new mathematical relaxation. Rejection reasons retain the original format
and are replayable by the separate stage15 exact verifier.
"""
from functools import lru_cache
from collections import Counter
from math import prod
import heapq,copy
from . import ordered_root_boxes as old,primitive as p
MONS=tuple(m for d in range(7) for m in p.monomials(d));LOOKUP={m:i for i,m in enumerate(MONS)}

def values(point):
 powers=[[1] for _ in point]
 for i,x in enumerate(point):
  for _ in range(6):powers[i].append(powers[i][-1]*x)
 return [powers[0][a]*powers[1][b]*powers[2][c]*powers[3][d]*powers[4][e] for a,b,c,d,e in MONS]
def compile_poly(poly):return tuple((LOOKUP[m],int(c)) for m,c in poly.items())
@lru_cache(maxsize=64)
def model(tail,sign):
 polys=old.conditions(tail,sign);gradients=old.root_gradients(tail,sign)
 assert all(len({sum(m) for m in q})==1 for q in polys)
 return tuple(compile_poly(q) for q in polys),tuple(tuple(compile_poly(d) for d in row) for row in gradients)
def upper(poly,lo,hi):return sum(c*(hi[i] if c>0 else lo[i]) for i,c in poly)
def magnitude(poly,lo,hi):
 lower=upper_bound=0
 for i,c in poly:
  a,b=(c*lo[i],c*hi[i]) if c>0 else (c*hi[i],c*lo[i]);lower+=a;upper_bound+=b
 return max(-lower,upper_bound)
def centered_values(box,N):
 lo,hi=box;center=(0,)+tuple(a+b for a,b in zip(lo,hi))+(2*N,)
 return values(tuple(b-a for a,b in zip(center,center[1:])))

@lru_cache(maxsize=32768)
def classify(tail,sign,box,N,epsilon=0):
 narrowed=old.contract(box,N)
 if narrowed is None:return {'kind':'order_domain'},None
 lo,hi=narrowed;glo,ghi=old.gap_bounds(narrowed,N);L,H=values(glo),values(ghi);polys,gradients=model(tail,sign)
 for i,q in enumerate(polys):
  if upper(q,L,H)<=0:return {'kind':'polynomial','index':i},narrowed
 low=old.root_bounds((0,)+lo+(N,));high=old.root_bounds((0,)+hi+(N,));order=old.order_indices(tail)
 for i,(a,b) in enumerate(zip(order,order[1:])):
  if low[a][0]>=high[b][1]:return {'kind':'derivative_order','edge':i},narrowed
 center=centered_values(narrowed,N);L2=H2=None;radii=tuple(b-a for a,b in zip(lo,hi))
 for i,(q,gradient) in enumerate(zip(polys,gradients)):
  bound=sum(c*center[j] for j,c in q)
  if bound>0:continue # Radius*absolute-gradient bounds are nonnegative.
  if L2 is None:L2=values(tuple(2*x for x in glo));H2=values(tuple(2*x for x in ghi))
  bound+=sum(radius*magnitude(d,L2,H2) for radius,d in zip(radii,gradient))
  if bound<=0:return {'kind':'centered_polynomial','index':i},narrowed
 if epsilon:
  for i,g in enumerate(ghi):
   if g<=epsilon:return {'kind':'boundary','gap':i,'upper':g},narrowed
 return None,narrowed

def replay(tail,sign,N,epsilon,tree,complete=False):
 counts=Counter();remaining=[]
 def walk(box,node,depth):
  reason,narrow=classify(tail,sign,box,N,epsilon)
  if 'kind' in node:
   kind=node['kind'];counts[kind]+=1
   if kind=='open':assert reason is None
   else:assert node==reason
   if kind in ('open','boundary'):
    assert not complete,'Unfinished cover';remaining.append({'box':narrow,'reason':node,'depth':depth})
   return
  assert set(node)=={'axis','left','right'} and reason is None
  axis=node['axis'];assert type(axis)is int and 0<=axis<4
  left,right=old.split(narrow,axis);walk(left,node['left'],depth+1);walk(right,node['right'],depth+1)
 walk(((0,)*4,(N,)*4),tree,0)
 return dict(counts),remaining

def search(tail,sign,N=2**20,epsilon=0,budget=8191,maxdepth=64,previous=None,progress=None):
 queue=[];serial=0;nodes=0;terminal=[]
 def consider(box,depth,node=None):
  nonlocal serial,nodes
  if node is None:nodes+=1
  reason,narrow=classify(tail,sign,box,N,epsilon)
  if reason:
   if node is None:node=dict(reason)
   else:assert node==reason
   return node
  if node is None:node={'kind':'open'}
  lo,hi=narrow;widths=[b-a for a,b in zip(lo,hi)]
  if depth<maxdepth and max(widths)>1:heapq.heappush(queue,(-prod(widths),depth,serial,narrow,node));serial+=1
  return node
 if previous is None:tree=consider(((0,)*4,(N,)*4),0)
 else:
  tree=copy.deepcopy(previous)
  def load(box,node,depth):
   nonlocal nodes
   nodes+=1
   if 'kind' in node:
    if node['kind']=='open':consider(box,depth,node)
    else:assert classify(tail,sign,box,N,epsilon)[0]==node
    return
   narrow=old.contract(box,N);left,right=old.split(narrow,node['axis']);load(left,node['left'],depth+1);load(right,node['right'],depth+1)
  load(((0,)*4,(N,)*4),tree,0)
  assert nodes<=budget
 while queue and nodes+2<=budget:
  _,depth,_,box,node=heapq.heappop(queue);lo,hi=box;axis=max(range(4),key=lambda j:(hi[j]-lo[j],-j));left,right=old.split(box,axis)
  node.clear();node.update(axis=axis,left=consider(left,depth+1),right=consider(right,depth+1))
  if progress is not None and nodes%8192==1:progress(nodes,len(queue))
 kinds,remaining=replay(tail,sign,N,epsilon,tree)
 leaves=sum(kinds.values());assert nodes==2*leaves-1
 counts={'closed':leaves-kinds.get('open',0)-kinds.get('boundary',0),'boundary':kinds.get('boundary',0),'open':kinds.get('open',0)}
 return tree,{'nodes':nodes,'splits':leaves-1,**kinds},counts,remaining
