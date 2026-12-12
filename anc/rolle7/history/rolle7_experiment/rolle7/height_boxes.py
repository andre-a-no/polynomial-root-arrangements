"""Exact bounds for a full-word comparison H(marker p)>H(marker n).

Derivative-root monotonicity gives both enclosures and 0<=dx/dr_j<=1.
The latter follows from monotonicity plus translation equivariance. Bounds
at the rational box center and over its four coordinate derivatives give
a rigorous centered upper bound. All arithmetic below is integral.
"""
from functools import lru_cache
from math import prod
from collections import Counter
import heapq
from . import ordered_root_boxes as base,ordered_root_batch as coarse
from .witnesses import from_integer_roots

def product_interval(items):
 lo=hi=1
 for a,b in items:
  p=(lo*a,lo*b,hi*a,hi*b);lo,hi=min(p),max(p)
 return lo,hi

def integral_range(rootslo,rootshi,x):
 """Range of 420*integral_0^x prod(t-r_i) dt; all r_i and x nonnegative."""
 clo=from_integer_roots(rootslo);chi=from_integer_roots(rootshi);n=len(rootslo)+1;lo=hi=0
 for k,(a,b) in enumerate(zip(clo,chi)):
  assert 420%(n-k)==0
  factor=420//(n-k);c,d=(a,b) if k%2==0 else (b,a)
  xa,xb=x[0]**(n-k),x[1]**(n-k)
  lo+=factor*(c*xa if c>=0 else c*xb);hi+=factor*(d*xb if d>=0 else d*xa)
 return lo,hi

@lru_cache(maxsize=131072)
def data(box,N):
 lo,hi=box;l=(0,)+lo+(N,);u=(0,)+hi+(N,)
 low=base.root_bounds(l);high=base.root_bounds(u)
 return l,u,tuple((a[0],b[1]) for a,b in zip(low,high))

def bound(tail,p,n,box,N,centered=True):
 l,u,markers=data(box,N);order=base.order_indices(tail);pi,ni=order[p],order[n];a,b=markers[pi],markers[ni]
 direct=integral_range(l,u,a)[1]-integral_range(l,u,b)[0]
 if not centered:return direct
 center=tuple(x+y for x,y in zip(l,u));cmarkers=base.root_bounds(center)
 total=integral_range(center,center,cmarkers[pi])[1]-integral_range(center,center,cmarkers[ni])[0]
 if total>0:return max(total,1)
 qa=(0,0) if pi<6 else product_interval([(a[0]-y,a[1]-x) for x,y in zip(l,u)])
 qb=(0,0) if ni<6 else product_interval([(b[0]-y,b[1]-x) for x,y in zip(l,u)])
 ja=(420*min(qa[0],0),420*max(qa[1],0));jb=(420*min(qb[0],0),420*max(qb[1],0))
 for j in range(1,5):
  lr=l[:j]+l[j+1:];ur=u[:j]+u[j+1:];ka=integral_range(lr,ur,a);kb=integral_range(lr,ur,b)
  gradient=(-ka[1]+kb[0]+ja[0]-jb[1],-ka[0]+kb[1]+ja[1]-jb[0])
  total+=(u[j]-l[j])*64*max(abs(gradient[0]),abs(gradient[1]))
 return total

def search(row,N,budget,maxdepth):
 tail=row['tail'];sign=row['mean_sign'];p=row['positive_marker'];n=row['negative_marker'];queue=[];serial=0;nodes=0
 @lru_cache(maxsize=65536)
 def classify(box):
  reason,narrow=coarse.classify(tail,sign,box,N,0)
  if reason:return reason,narrow
  if bound(tail,p,n,narrow,N,False)<=0:return {'kind':'height_direct'},narrow
  if bound(tail,p,n,narrow,N,True)<=0:return {'kind':'height_centered'},narrow
  return None,narrow
 def consider(box,depth):
  nonlocal serial,nodes
  nodes+=1;reason,narrow=classify(box)
  if reason:return reason
  node={'kind':'open'};lo,hi=narrow;width=[b-a for a,b in zip(lo,hi)]
  if depth<maxdepth and max(width)>1:heapq.heappush(queue,(-prod(width),depth,serial,narrow,node));serial+=1
  return node
 tree=consider(((0,)*4,(N,)*4),0)
 while queue and nodes+2<=budget:
  _,depth,_,box,node=heapq.heappop(queue);lo,hi=box;axis=max(range(4),key=lambda j:(hi[j]-lo[j],-j));left,right=base.split(box,axis)
  node.clear();node.update(axis=axis,left=consider(left,depth+1),right=consider(right,depth+1))
 counts=Counter();remaining=[]
 def walk(box,node,depth):
  narrow=base.contract(box,N)
  if 'kind' in node:
   counts[node['kind']]+=1
   if node['kind']=='open':remaining.append({'box':narrow,'depth':depth,'reason':node})
   return
  left,right=base.split(narrow,node['axis']);walk(left,node['left'],depth+1);walk(right,node['right'],depth+1)
 walk(((0,)*4,(N,)*4),tree,0)
 assert nodes==2*sum(counts.values())-1
 return {'tree':tree,'statistics':dict(counts,nodes=nodes),'remaining_boxes':remaining,'complete':not remaining}
