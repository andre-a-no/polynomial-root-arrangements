"""Independent Fraction checks of the height conditions and prior cover leaves."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import json,copy,time,hashlib
from verify_stage16_tree import verify as old_verify
from verify_stage15_independent import enclosure
ROOT=Path(__file__).resolve().parent
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):
 v=[a*b for a in x for b in y];return min(v),max(v)
def neg(x):return -x[1],-x[0]
def power(x,k):
 v=[a**k for a in x]
 if k>0 and k%2==0 and x[0]<=0<=x[1]:v.append(F(0))
 return min(v),max(v)
def integral(roots,x):
 """Independent expansion in elementary symmetric functions, no scale 420."""
 degree=len(roots);out=(F(0),F(0))
 for k in range(degree+1):
  e=(F(0),F(0))
  for combo in combinations(roots,k):
   term=(F(1),F(1))
   for r in combo:term=mul(term,r)
   e=add(e,term)
  if k%2:e=neg(e)
  out=add(out,mul(mul(e,power(x,degree-k+1)),(F(1,degree-k+1),)*2))
 return out
def product(roots,x):
 out=F(1),F(1)
 for r in roots:out=mul(out,add(x,neg(r)))
 return out
def height_upper(record,box,centered):
 N=record['grid'];lo,hi=box;l=(0,*lo,N);u=(0,*hi,N);rootbox=[(F(a,N),F(b,N)) for a,b in zip(l,u)]
 used=[0]*6;markers=[]
 for c in record['tail']:j=int(c);markers.append((j,used[j]));used[j]+=1
 pi=markers[record['positive_marker']];ni=markers[record['negative_marker']]
 def marker(rootlo,roothi,node,den):return F(enclosure(rootlo,*node)[0],den),F(enclosure(roothi,*node)[1],den)
 a=marker(l,u,pi,N);b=marker(l,u,ni,N)
 if not centered:return integral(rootbox,a)[1]-integral(rootbox,b)[0]
 center=tuple(x+y for x,y in zip(l,u));centerbox=[(F(x,2*N),)*2 for x in center];ac=marker(center,center,pi,2*N);bc=marker(center,center,ni,2*N)
 result=integral(centerbox,ac)[1]-integral(centerbox,bc)[0]
 qa=(F(0),)*2 if pi[0]==0 else mul(product(rootbox,a),(F(0),F(1)))
 qb=(F(0),)*2 if ni[0]==0 else mul(product(rootbox,b),(F(0),F(1)))
 for j in range(1,5):
  omitted=rootbox[:j]+rootbox[j+1:];grad=add(add(neg(integral(omitted,a)),integral(omitted,b)),add(qa,neg(qb)))
  result+=F(u[j]-l[j],2*N)*max(abs(v) for v in grad)
 return result

def verify_record(path):
 path=Path(path);r=json.loads(path.read_text());reduced=copy.deepcopy(r);height_leaves={};counts=Counter()
 def transform(node,path):
  if node.get('kind') in ('height_direct','height_centered'):
   height_leaves[path]=node['kind'];counts[node['kind']]+=1;node.clear();node['kind']='open';return
  if 'kind' not in node:transform(node['left'],path+(0,));transform(node['right'],path+(1,))
 transform(reduced['tree'],());basecounts,remaining=old_verify(reduced)
 def walk(lo,hi,node,path):
  lo=tuple(max(lo[:j+1]) for j in range(4));hi=tuple(min(hi[j:]) for j in range(4))
  if path in height_leaves:assert height_upper(r,(lo,hi),height_leaves[path]=='height_centered')<=0;return
  if 'kind' in node:return
  j=node['axis'];mid=(lo[j]+hi[j])//2;left=list(hi);left[j]=mid;right=list(lo);right[j]=mid
  walk(lo,tuple(left),node['left'],path+(0,));walk(tuple(right),hi,node['right'],path+(1,))
 walk((0,)*4,(r['grid'],)*4,r['tree'],())
 assert basecounts.get('open',0)-sum(counts.values())==len(r['remaining_boxes'])
 assert r['complete']==(not r['remaining_boxes'])
 return {'file':str(path.relative_to(ROOT)),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'height_leaves':dict(counts),'remaining_boxes':len(r['remaining_boxes']),'complete':r['complete']}
def main():
 start=time.monotonic();paths=sorted((ROOT/'results/stage17/height_pairs').glob('*.json'))+sorted((ROOT/'results/stage17/missing_height_pairs').glob('*.json'))
 with ProcessPoolExecutor(max_workers=8) as pool:rows=list(pool.map(verify_record,paths))
 out={'records':rows,'elapsed_seconds':time.monotonic()-start};(ROOT/'results/stage17/height_independent_check.json').write_text(json.dumps(out,indent=2)+'\n');print('VERIFIED',len(rows),'trees',sum(sum(r['height_leaves'].values()) for r in rows),'height leaves',out['elapsed_seconds'],'seconds')
if __name__=='__main__':main()
