"""Finite covers with canceled critical-endpoint span factors."""
from collections import Counter
from math import prod
import copy,heapq
from . import ordered_root_boxes as base,ordered_root_batch as coarse,critical_bridge as bridge

def search(row,N,budget,maxdepth,previous=None,progress=None):
 tail=row['tail'];sign=row['mean_sign'];p=row['positive_marker'];n=row['negative_marker'];queue=[];serial=nodes=0
 def classify(box):
  narrowed=base.contract(box,N)
  if narrowed is None:return {'kind':'order_domain'},None
  if bridge.bound(tail,p,n,narrowed,N)<=0:return {'kind':'critical_bridge_direct'},narrowed
  reason,narrowed=coarse.classify(tail,sign,narrowed,N,0)
  if reason:return reason,narrowed
  if bridge.bound(tail,p,n,narrowed,N,True)<=0:return {'kind':'critical_bridge_centered'},narrowed
  return None,narrowed
 def consider(box,depth,node=None):
  nonlocal serial,nodes
  if node is None:nodes+=1;node={}
  reason,narrow=classify(box)
  if reason:node.clear();node.update(reason);return node
  node.clear();node['kind']='open';lo,hi=narrow;width=[b-a for a,b in zip(lo,hi)]
  if depth<maxdepth and max(width)>1:heapq.heappush(queue,(-prod(width),depth,serial,narrow,node));serial+=1
  return node
 if previous is None:tree=consider(((0,)*4,(N,)*4),0)
 else:
  tree=copy.deepcopy(previous)
  def load(box,node,depth):
   nonlocal nodes
   nodes+=1
   if node.get('kind')=='open':consider(box,depth,node);return
   if 'kind' in node:return # All old reasons are checked by the separate verifier.
   narrow=base.contract(box,N);assert narrow is not None;left,right=base.split(narrow,node['axis']);load(left,node['left'],depth+1);load(right,node['right'],depth+1)
  load(((0,)*4,(N,)*4),tree,0);assert nodes<=budget
 while queue and nodes+2<=budget:
  _,depth,_,box,node=heapq.heappop(queue);lo,hi=box;axis=max(range(4),key=lambda j:(hi[j]-lo[j],-j));left,right=base.split(box,axis)
  node.clear();node.update(axis=axis,left=consider(left,depth+1),right=consider(right,depth+1))
  if progress and nodes%16384==1:progress(nodes,len(queue))
 counts=Counter();remaining=[]
 def walk(box,node,depth):
  narrow=base.contract(box,N)
  if 'kind' in node:
   counts[node['kind']]+=1
   if node['kind']=='open':remaining.append({'box':narrow,'depth':depth,'reason':node})
   return
  left,right=base.split(narrow,node['axis']);walk(left,node['left'],depth+1);walk(right,node['right'],depth+1)
 walk(((0,)*4,(N,)*4),tree,0);assert nodes==2*sum(counts.values())-1
 return {'tree':tree,'statistics':dict(counts,nodes=nodes),'remaining_boxes':remaining,'complete':not remaining}
