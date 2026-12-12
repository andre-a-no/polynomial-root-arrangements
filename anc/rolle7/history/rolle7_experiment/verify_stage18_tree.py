"""Independent replay of original and factored height conditions.

Root isolations use the older independent Taylor-shift checker. Bernstein
coefficients use a recursive binomial-product recurrence; beta integrals
are computed as rational numbers. Centered bounds are derived in the
original integer coordinates with explicit homogeneity scaling.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from collections import Counter
import json,copy,hashlib
from verify_stage16_tree import verify as old_verify
from verify_stage15_independent import enclosure
from verify_stage17_heights import height_upper

SPECIAL={'bridge_direct','bridge_centered','critical_bridge_direct','critical_bridge_centered','height_direct','height_centered'}
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 p=[x*y for x in a for y in b];return min(p),max(p)
def neg(a):return -a[1],-a[0]
def times(a,c):return mul(a,(c,c))
def integrate(a,b,lp=0,rp=0):
 n=len(a)
 @lru_cache(None)
 def coefficient(m,k):
  if k<0 or k>m:return (0,0)
  if m==0:return (1,1)
  return add(mul(a[m-1],coefficient(m-1,k)),mul(b[m-1],coefficient(m-1,k-1)))
 out=(0,0)
 for k in range(n+1):
  factor=F(420*factorial(k+rp)*factorial(n-k+lp),factorial(n+lp+rp+1))
  assert factor.denominator==1
  out=add(out,times(coefficient(n,k),factor.numerator))
 return out

def layout(tail):
 used=[0]*6;markers=[]
 for c in tail:
  j=int(c);markers.append((j,used[j]));used[j]+=1
 assert used==[6,5,4,3,2,1]
 return markers

def marker_bounds(l,u,node):return enclosure(l,*node)[0],enclosure(u,*node)[1]
def diffs(marker,l,u):return tuple((marker[0]-b,marker[1]-a) for a,b in zip(l,u))
def jac6(node,j):
 if node[0]==0:return (6,6) if node[1]==j else (0,0)
 if node[0]==5:return (1,1)
 return (0,6)

def bound(rec,box,kind):
 N=rec['grid'];lo,hi=box;l=(0,*lo,N);u=(0,*hi,N);markers=layout(rec['tail']);p,n=rec['positive_marker'],rec['negative_marker'];left,right=sorted((p,n));ai,bi=markers[left],markers[right];sgn=1 if p>n else -1
 critical=kind.startswith('critical_');centered=kind.endswith('_centered');a=marker_bounds(l,u,ai);b=marker_bounds(l,u,bi);da,db=diffs(a,l,u),diffs(b,l,u)
 if critical:
  assert ai==(2,0) and bi==(0,2) and n<p
  indices=[0,1,3,4,5];lp=1;sgn=-1
  if not centered:
   ds=[list(da),list(db)];positions={node:i for i,node in enumerate(markers)}
   for values,pos in zip(ds,(left,right)):
    for i,(x,y) in enumerate(values):
     rootpos=positions[0,i]
     if pos==rootpos:x=y=0
     elif pos>rootpos:x=max(x,0)
     else:y=min(y,0)
     if x>y:return -1
     values[i]=x,y
   da,db=map(tuple,ds)
 else:indices=list(range(6));lp=0
 xa=tuple(da[i] for i in indices);xb=tuple(db[i] for i in indices)
 if not centered:return times(integrate(xa,xb,lp),sgn)[1]
 center=tuple(x+y for x,y in zip(l,u));ca=diffs(marker_bounds(center,center,ai),center,center);cb=diffs(marker_bounds(center,center,bi),center,center)
 total=6*times(integrate(tuple(ca[i] for i in indices),tuple(cb[i] for i in indices),lp),sgn)[1]
 partial={};A=B=(0,0)
 for k,j in enumerate(indices):
  za=xa[:k]+xa[k+1:];zb=xb[:k]+xb[k+1:];partial[j]=integrate(za,zb,lp)
  A=add(A,integrate(za,zb,lp+1));B=add(B,integrate(za,zb,lp,1))
 for j in range(1,5):
  derivative=add(times(partial.get(j,(0,0)),-6),add(mul(jac6(ai,j),A),mul(jac6(bi,j),B)))
  total+=(16 if critical else 32)*(u[j]-l[j])*max(abs(v) for v in derivative)
 return total

def verify(rec,require_complete=False):
 reduced=copy.deepcopy(rec);special={};counts=Counter()
 def replace(node,path):
  if node.get('kind') in SPECIAL:
   assert set(node)=={'kind'};special[path]=node['kind'];counts[node['kind']]+=1;node.clear();node['kind']='open'
  elif 'kind' not in node:replace(node['left'],path+(0,));replace(node['right'],path+(1,))
 replace(reduced['tree'],());basecounts,remaining=old_verify(reduced)
 open_boxes=[]
 def walk(lo,hi,node,path,depth):
  lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
  if path in special:
   kind=special[path];score=height_upper(rec,(lo,hi),kind.endswith('centered')) if kind.startswith('height_') else bound(rec,(lo,hi),kind)
   assert score<=0,(path,kind,score);return
  if 'kind' in node:
   if node['kind']=='open':open_boxes.append({'box':(lo,hi),'depth':depth,'reason':node})
   return
  j=node['axis'];mid=(lo[j]+hi[j])//2;left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
  walk(lo,tuple(left),node['left'],path+(0,),depth+1);walk(tuple(right),hi,node['right'],path+(1,),depth+1)
 walk((0,)*4,(rec['grid'],)*4,rec['tree'],(),0)
 open_count=basecounts.get('open',0)-len(special);assert open_count==len(rec['remaining_boxes']) and rec['complete']==(open_count==0)
 freeze=lambda rows:sorted((tuple(v['box'][0]),tuple(v['box'][1]),v['depth'],json.dumps(v['reason'],sort_keys=True)) for v in rows)
 assert freeze(open_boxes)==freeze(rec['remaining_boxes'])
 assert not require_complete or rec['complete'];basecounts['open']=open_count
 for k,v in counts.items():basecounts[k]=v
 return {'counts':basecounts,'open':open_count,'complete':rec['complete']}

def verify_file(path):
 path=Path(path);raw=path.read_bytes();r=json.loads(raw);return {'file':str(path),'sha256':hashlib.sha256(raw).hexdigest(),**verify(r)}
