"""Replay partial or complete trees, checking only the recorded exact reason.

Uses the independent Taylor-shift/Fraction arithmetic of the stage15 checker.
An open leaf is conservative; it need not be proved irreducible to be retained.
"""
from collections import Counter
from fractions import Fraction as F
from math import prod
from rolle7.primitive import constraints
from verify_stage15_independent import upper,partial,enclosure
def verify(record,complete=False):
 N=record['grid'];tail=record['tail'];polys=constraints(tail,record['mean_sign']);derivatives=[[partial(q,j) for j in range(4)] for q in polys]
 used=[0]*6;markers=[]
 for label in tail:
  j=int(label);markers.append((j,used[j]));used[j]+=1
 assert used==[6,5,4,3,2,1];counts=Counter();remaining=[]
 def walk(lower,hi,node,depth):
  lower=tuple(max(lower[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4));l=(0,)+lower+(N,);u=(0,)+hi+(N,)
  impossible=any(a>b for a,b in zip(l,u)) or any(l[j]>=u[j+1] for j in range(5));kind=node.get('kind')
  if kind is not None:counts[kind]+=1
  if impossible:assert node=={'kind':'order_domain'};return
  assert kind!='order_domain';gaps=[(max(0,l[j+1]-u[j]),u[j+1]-l[j]) for j in range(5)]
  if kind=='open':
   assert not complete and node=={'kind':'open'};remaining.append({'box':(lower,hi),'reason':node,'depth':depth});return
  if kind=='boundary':
   assert not complete and set(node)=={'kind','gap','upper'};i=node['gap'];assert type(i)is int and 0<=i<5
   assert node['upper']==gaps[i][1]<=record['epsilon'];remaining.append({'box':(lower,hi),'reason':node,'depth':depth});return
  if kind in ('polynomial','centered_polynomial'):
   assert set(node)=={'kind','index'};i=node['index'];assert type(i)is int and 0<=i<len(polys)
   if kind=='polynomial':assert upper(polys[i],gaps)<=0;return
   center=[F(a+b,2) for a,b in zip(l,u)];gc=[b-a for a,b in zip(center,center[1:])]
   bound=sum(c*prod(x**e for x,e in zip(gc,powers)) for powers,c in polys[i].items())
   for j,gradient in enumerate(derivatives[i]):bound+=F(hi[j]-lower[j],2)*max(upper(gradient,gaps),upper({m:-c for m,c in gradient.items()},gaps))
   assert bound<=0;return
  if kind=='derivative_order':
   assert set(node)=={'kind','edge'};i=node['edge'];assert type(i)is int and 0<=i<20;a,b=markers[i:i+2]
   assert enclosure(l,*a)[0]>=enclosure(u,*b)[1];return
  assert kind is None and set(node)=={'axis','left','right'}
  j=node['axis'];assert type(j)is int and 0<=j<4;mid=(lower[j]+hi[j])//2;assert lower[j]<mid<hi[j]
  left=list(hi);left[j]=mid;right=list(lower);right[j]=mid
  walk(lower,tuple(left),node['left'],depth+1);walk(tuple(right),hi,node['right'],depth+1)
 walk((0,)*4,(N,)*4,record['tree'],0)
 return dict(counts),remaining
