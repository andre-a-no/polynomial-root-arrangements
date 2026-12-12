"""Exact interval rejection using ALL roots of a sextic and its derivatives.

Coordinates are the four inner sextic roots, with outer roots fixed at 0,N.
Derivative-root bounds use monotonicity in the original roots and exact
Descartes counts at integer test points. Height inequalities use rigorous
integer interval upper bounds. Boundary leaves are never exclusions.
"""
from functools import lru_cache
from .witnesses import from_integer_roots,differentiate
from . import primitive as p

def evaluate(coeff,x):
 value=0
 for a in coeff:value=value*x+a
 return value

@lru_cache(maxsize=65536)
def root_bounds(roots):
 """Integer enclosures of each root of each derivative, multiplicities kept."""
 roots=tuple(roots);assert len(roots)==6 and list(roots)==sorted(roots)
 polys=[from_integer_roots(list(roots))]
 for _ in range(6):polys.append(differentiate(polys[-1]))
 cache={}
 def query(x):
  if x not in cache:
   signs=[(v>0)-(v<0) for q in polys for v in [evaluate(q,x)]];variations=[0]*7;previous=0;v=0
   for j in range(6,-1,-1):
    if signs[j]:
     if previous and previous!=signs[j]:v+=1
     previous=signs[j]
    variations[j]=v
   cache[x]=(signs,variations)
  return cache[x]
 out=[(r,r) for r in roots]
 for j in range(1,6):
  degree=6-j
  def position(x):
   signs,V=query(x);multiplicity=0
   for sign in signs[j:]:
    if sign:break
    multiplicity+=1
   return degree-V[j]-multiplicity,degree-V[j]
  left_equal=position(roots[0])[1];right_less=position(roots[-1])[0]
  for index in range(degree):
   if index<left_equal:out.append((roots[0],roots[0]));continue
   if index>=right_less:out.append((roots[-1],roots[-1]));continue
   lo,hi=roots[0],roots[-1]
   while hi-lo>1:
    mid=(lo+hi)//2;less,upto=position(mid)
    if less<=index<upto:lo=hi=mid;break
    if upto>index:hi=mid
    else:lo=mid
   out.append((lo,hi))
 return tuple(out)

def order_indices(tail):
 offsets=(0,6,11,15,18,20);used=[0]*6;order=[]
 for c in tail:
  j=int(c);order.append(offsets[j]+used[j]);used[j]+=1
 assert used==[6,5,4,3,2,1]
 return tuple(order)

def contract(box,N):
 lo=list(box[0]);hi=list(box[1]);assert len(lo)==len(hi)==4
 for i in range(1,4):lo[i]=max(lo[i],lo[i-1])
 for i in range(2,-1,-1):hi[i]=min(hi[i],hi[i+1])
 lower=[0]+lo+[N];upper=[0]+hi+[N]
 if any(a>b for a,b in zip(lo,hi)) or any(lower[i]>=upper[i+1] for i in range(5)):return None
 return tuple(lo),tuple(hi)

def gap_bounds(box,N):
 lo,hi=box;lower=[0]+list(lo)+[N];upper=[0]+list(hi)+[N]
 return tuple(max(0,lower[i+1]-upper[i]) for i in range(5)),tuple(upper[i+1]-lower[i] for i in range(5))

def polynomial_upper(poly,lo,hi):
 powers_lo=[[1] for _ in lo];powers_hi=[[1] for _ in hi]
 degrees=[max((mon[i] for mon in poly),default=0) for i in range(len(lo))]
 for i,d in enumerate(degrees):
  for k in range(d):powers_lo[i].append(powers_lo[i][-1]*lo[i]);powers_hi[i].append(powers_hi[i][-1]*hi[i])
 total=0
 for mon,c in poly.items():
  term=c;table=powers_hi if c>0 else powers_lo
  for i,e in enumerate(mon):term*=table[i][e]
  total+=term
 return total

@lru_cache(maxsize=32)
def conditions(tail,sign):return tuple(p.constraints(tail,sign))

@lru_cache(maxsize=32)
def root_gradients(tail,sign):
 """Derivative in inner-root coordinates: d/dg_i - d/dg_(i+1)."""
 result=[]
 for poly in conditions(tail,sign):
  row=[]
  for axis in range(4):
   derivative={}
   for mon,c in poly.items():
    for i,sgn in ((axis,1),(axis+1,-1)):
     if mon[i]:
      powers=list(mon);powers[i]-=1;key=tuple(powers)
      derivative[key]=derivative.get(key,0)+sgn*c*mon[i]
   row.append({m:c for m,c in derivative.items() if c})
  result.append(tuple(row))
 return tuple(result)

def centered_upper(poly,gradients,box,N):
 """Upper bound for 2**degree B, via exact mean-value root gradients."""
 lo,hi=box;center=[0]+[a+b for a,b in zip(lo,hi)]+[2*N]
 center_gaps=tuple(b-a for a,b in zip(center,center[1:]));glo,ghi=gap_bounds(box,N)
 glo=tuple(2*x for x in glo);ghi=tuple(2*x for x in ghi)
 value=polynomial_upper(poly,center_gaps,center_gaps)
 for radius,gradient in zip((b-a for a,b in zip(lo,hi)),gradients):
  bound=max(polynomial_upper(gradient,glo,ghi),polynomial_upper({m:-c for m,c in gradient.items()},glo,ghi))
  value+=radius*bound
 return value

@lru_cache(maxsize=131072)
def classify(tail,sign,box,N,epsilon=0,bound_mode='termwise'):
 assert bound_mode in ('termwise','centered')
 narrowed=contract(box,N)
 if narrowed is None:return {'kind':'order_domain'},None
 lo,hi=narrowed;glo,ghi=gap_bounds(narrowed,N)
 for i,q in enumerate(conditions(tail,sign)):
  value=polynomial_upper(q,glo,ghi)
  if value<=0:return {'kind':'polynomial','index':i},narrowed
 low=root_bounds((0,)+lo+(N,));high=root_bounds((0,)+hi+(N,));order=order_indices(tail)
 for i,(a,b) in enumerate(zip(order,order[1:])):
  if low[a][0]>=high[b][1]:return {'kind':'derivative_order','edge':i},narrowed
 if bound_mode=='centered':
  for i,(q,g) in enumerate(zip(conditions(tail,sign),root_gradients(tail,sign))):
   if centered_upper(q,g,narrowed,N)<=0:return {'kind':'centered_polynomial','index':i},narrowed
 if epsilon:
  for i,u in enumerate(ghi):
   if u<=epsilon:return {'kind':'boundary','gap':i,'upper':u},narrowed
 return None,narrowed

def split(box,axis):
 lo,hi=box;mid=(lo[axis]+hi[axis])//2
 if not lo[axis]<mid<hi[axis]:raise ValueError('Unsplitable interval')
 left_hi=list(hi);left_hi[axis]=mid;right_lo=list(lo);right_lo[axis]=mid
 return (lo,tuple(left_hi)),(tuple(right_lo),hi)

def verify(tail,sign,N,epsilon,tree,complete=False,bound_mode='termwise'):
 def walk(box,node):
  reason,narrowed=classify(tail,sign,box,N,epsilon,bound_mode)
  if node.get('kind') in ('order_domain','polynomial','derivative_order','centered_polynomial','boundary'):
   assert reason==node,'Incorrect exact box rejection'
   if complete and node['kind']=='boundary':raise ValueError('Unresolved boundary')
   return {'closed':int(node['kind']!='boundary'),'boundary':int(node['kind']=='boundary'),'open':0}
  if node.get('kind')=='open':
   if complete:raise ValueError('Unresolved box')
   assert reason is None and narrowed is not None
   return {'closed':0,'boundary':0,'open':1}
  if set(node)!={'axis','left','right'} or narrowed is None:raise ValueError('Malformed interval cover')
  assert reason is None
  axis=node['axis'];assert type(axis)is int and 0<=axis<4
  a,b=split(narrowed,axis);left=walk(a,node['left']);right=walk(b,node['right'])
  return {k:left[k]+right[k] for k in left}
 return walk(((0,)*4,(N,)*4),tree)

def search(tail,sign,N=2**20,epsilon=2**14,budget=4095,maxdepth=48,bound_mode='termwise',progress=None):
 from collections import Counter
 import heapq
 from math import prod
 stats=Counter();open_boxes=[];queue=[];serial=0
 def create(box,depth):
  nonlocal serial
  stats['nodes']+=1;reason,narrowed=classify(tail,sign,box,N,epsilon,bound_mode)
  if reason:
   stats[reason['kind']]+=1
   if reason['kind']=='boundary':open_boxes.append({'box':narrowed,'reason':reason,'depth':depth})
   return reason
  lo,hi=narrowed;widths=[b-a for a,b in zip(lo,hi)];node={'kind':'open'}
  if depth<maxdepth and max(widths)>1:
   heapq.heappush(queue,(-prod(widths),depth,serial,narrowed,node));serial+=1
  else:open_boxes.append({'box':narrowed,'reason':{'kind':'open'},'depth':depth})
  return node
 tree=create(((0,)*4,(N,)*4),0)
 while queue and stats['nodes']+2<=budget:
  _,depth,_,box,node=heapq.heappop(queue);lo,hi=box;axis=max(range(4),key=lambda i:(hi[i]-lo[i],-i));left,right=split(box,axis)
  node.clear();node.update(axis=axis,left=create(left,depth+1),right=create(right,depth+1));stats['splits']+=1
  if progress is not None and stats['splits']%2048==0:progress(dict(stats))
 open_boxes.extend({'box':box,'reason':{'kind':'open'},'depth':depth} for _,depth,_,box,node in queue);stats['open']=sum(r['reason']['kind']=='open' for r in open_boxes)
 counts=verify(tail,sign,N,epsilon,tree,bound_mode=bound_mode);return tree,dict(stats),counts,open_boxes
