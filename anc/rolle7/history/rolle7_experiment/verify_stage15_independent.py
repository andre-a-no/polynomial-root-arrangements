"""Independent replay of COMPLETE covers, without ordered_root_boxes imports.

Uses direct Taylor shifts and root-specific bisection for derivative markers,
and Fraction centers in original (not doubled) coordinates for height bounds.
The inherited primitive polynomial model is shared; this is an independent
implementation of interval arithmetic, not an independent mathematical review.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,prod
from collections import Counter
from pathlib import Path
import json,time
from rolle7.primitive import constraints
ROOT=Path(__file__).resolve().parent

@lru_cache(maxsize=65536)
def polynomial(roots,order):
 coefficients=[1]
 for root in roots:
  new=[0]*(len(coefficients)+1)
  for k,c in enumerate(coefficients):new[k]-=root*c;new[k+1]+=c
  coefficients=new
 for _ in range(order):coefficients=[k*c for k,c in enumerate(coefficients)][1:]
 return tuple(coefficients)

def root_counts(coeff,x):
 # Coefficients of f(x+t), computed directly, rather than derivative Horner.
 shifted=[sum(coeff[k]*comb(k,j)*x**(k-j) for k in range(j,len(coeff))) for j in range(len(coeff))]
 signs=[1 if v>0 else -1 for v in shifted if v]
 greater=sum(a!=b for a,b in zip(signs,signs[1:]));multiplicity=next(i for i,v in enumerate(shifted) if v)
 return len(coeff)-1-greater-multiplicity,len(coeff)-1-greater

@lru_cache(maxsize=65536)
def enclosure(roots,j,k):
 if j==0:return roots[k],roots[k]
 coeff=polynomial(roots,j);left,right=roots[0],roots[-1]
 if k<root_counts(coeff,left)[1]:return left,left
 if k>=root_counts(coeff,right)[0]:return right,right
 while right-left>1:
  middle=(left+right)//2;below,atmost=root_counts(coeff,middle)
  if below<=k<atmost:return middle,middle
  if below>k:right=middle
  else:left=middle
 return left,right

def upper(poly,intervals):
 total=0
 for powers,c in poly.items():
  bounds=[(a**e,b**e) for (a,b),e in zip(intervals,powers)]
  low=prod(a for a,b in bounds);high=prod(b for a,b in bounds)
  total+=max(c*low,c*high)
 return total

def partial(poly,axis):
 result={}
 for powers,c in poly.items():
  for j in (axis,axis+1):
   if powers[j]:
    key=tuple(e-(i==j) for i,e in enumerate(powers));value=c*powers[j]*(1 if j==axis else -1)
    result[key]=result.get(key,0)+value
 return {m:c for m,c in result.items() if c}

def verify(record):
 N=record['grid'];tail=record['tail'];polys=constraints(tail,record['mean_sign']);derivatives=[[partial(poly,j) for j in range(4)] for poly in polys]
 used=[0]*6;markers=[]
 for label in tail:
  j=int(label);markers.append((j,used[j]));used[j]+=1
 assert used==[6,5,4,3,2,1];counts=Counter()
 def walk(lower,upper_roots,node):
  lower=tuple(max(lower[:j+1]) for j in range(4));upper_roots=tuple(min(upper_roots[j:]) for j in range(4))
  l=(0,)+lower+(N,);u=(0,)+upper_roots+(N,)
  impossible=any(a>b for a,b in zip(l,u)) or any(l[j]>=u[j+1] for j in range(5))
  kind=node.get('kind');counts[kind if kind is not None else 'split']+=1
  if impossible:assert node=={'kind':'order_domain'};return
  assert kind!='order_domain'
  gaps=[(max(0,l[j+1]-u[j]),u[j+1]-l[j]) for j in range(5)]
  if kind=='polynomial':
   assert upper(polys[node['index']],gaps)<=0;return
  if kind=='centered_polynomial':
   i=node['index'];center=[F(a+b,2) for a,b in zip(l,u)];gc=[b-a for a,b in zip(center,center[1:])]
   bound=sum(c*prod(x**e for x,e in zip(gc,powers)) for powers,c in polys[i].items())
   for j,gradient in enumerate(derivatives[i]):
    size=max(upper(gradient,gaps),upper({m:-c for m,c in gradient.items()},gaps))
    bound+=F(upper_roots[j]-lower[j],2)*size
   assert bound<=0;return
  if kind=='derivative_order':
   a,b=markers[node['edge']:node['edge']+2]
   assert enclosure(l,*a)[0]>=enclosure(u,*b)[1];return
  assert kind is None and set(node)=={'axis','left','right'},'Unfinished or malformed cover'
  j=node['axis'];assert type(j)is int and 0<=j<4;mid=(lower[j]+upper_roots[j])//2;assert lower[j]<mid<upper_roots[j]
  high=list(upper_roots);high[j]=mid;low=list(lower);low[j]=mid
  walk(lower,tuple(high),node['left']);walk(tuple(low),upper_roots,node['right'])
 walk((0,)*4,(N,)*4,record['tree'])
 return dict(counts)

def main():
 start=time.monotonic();results=[]
 for path in sorted((ROOT/'results/stage15').glob('boxes_*.json')):
  r=json.loads(path.read_text())
  if not r['full_family_exclusion']:continue
  counts=verify(r);assert counts.pop('split')+1==sum(counts.values())
  assert sum(counts.values())==r['verified_counts']['closed']
  results.append({'file':str(path.relative_to(ROOT)),'leaf_types':counts,'complete':True})
  print('independently verified',path.name,counts,flush=True)
 assert results
 (ROOT/'results/stage15/independent_verification.json').write_text(json.dumps({'records':results,'wall_seconds':round(time.monotonic()-start,3),'shared_dependency':'primitive.constraints; all interval and marker arithmetic reimplemented'},indent=2)+'\n')
if __name__=='__main__':main()
