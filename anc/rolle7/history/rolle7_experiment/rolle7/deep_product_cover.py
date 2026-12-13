"""Extend prior closed branches while retaining every equality face."""
from . import refined_cover as r,product_cone as products,polynomial_cone as pc,multinode_confluent as c
def verify_partial(E,B,nv,tree):
 if set(tree)=={'certificate'}:products.verify(E,B,nv,tree['certificate']);return 1,0
 if set(tree)=={'open','attempts'}:
  if tree['open'] is not True:raise ValueError('Invalid open leaf')
  return 0,1
 if set(tree)!={'i','j','ratio','equal','above','below'}:raise ValueError('Missing cover branch')
 i,j,ratio=tree['i'],tree['j'],tree['ratio']
 if type(i)is not int or type(j)is not int or len(ratio)!=2 or any(type(v)is not int or v<=0 for v in ratio):raise ValueError('Invalid split')
 counts=[verify_partial(r.transform(E,nv,i,j,ratio,b),r.transform(B,nv,i,j,ratio,b),nv-(b=='equal'),tree[b]) for b in ('equal','above','below')]
 return sum(v[0] for v in counts),sum(v[1] for v in counts)
def verify_complete(E,B,nv,tree):
 counts=verify_partial(E,B,nv,tree)
 if counts[1]:raise ValueError('Incomplete cover is not an exclusion')
 return counts[0]
def search(mode,key,seeds,depth=2,limit=128):
 E,B=c.constraints(mode,key);nv=c.nv(mode);seedmap={tuple(v['path']):v['identity'] for v in seeds};stats={'nodes':0,'reused':0,'new_closed':0,'attempts':0}
 def visit(E,B,nv,path):
  stats['nodes']+=1
  if tuple(path) in seedmap:
   identity=seedmap[tuple(path)];pc.verify(E,B,nv,identity);stats['reused']+=1;return {'certificate':{'products':[],'identity':identity}}
  attempts=[]
  for degree,seconds in ((5,1.),(6,2.)):
   certificate,status,n=products.solve(E,B,nv,degree,seconds,limit);stats['attempts']+=1;attempts.append({'degree':degree,'seconds':seconds,'status':status,'products':n})
   if certificate:stats['new_closed']+=1;return {'certificate':certificate}
  if len(path)>=depth:return {'open':True,'attempts':attempts}
  i,j=(0,nv-1) if not path else (1,nv-2)
  if i>=j:i,j=0,nv-1
  node={'i':i,'j':j,'ratio':[1,1]}
  for branch in ('equal','above','below'):node[branch]=visit(r.transform(E,nv,i,j,(1,1),branch),r.transform(B,nv,i,j,(1,1),branch),nv-(branch=='equal'),path+[branch])
  return node
 tree=visit(E,B,nv,[]);closed,opened=verify_partial(*c.constraints(mode,key,original=True),c.nv(mode),tree);stats.update(closed_leaves=closed,open_leaves=opened)
 return tree,stats
def extend(mode,key,old_tree,depth=3,limit=384,seconds=5.):
 """Continue only open leaves; retain every exact earlier leaf unchanged."""
 E,B=c.constraints(mode,key);nv=c.nv(mode);verify_partial(E,B,nv,old_tree);stats={'new_closed':0,'attempts':0,'old_closed_kept':0}
 def fresh(E,B,nv,d,previous):
  certificate,status,n=products.solve(E,B,nv,6,seconds,limit);stats['attempts']+=1
  attempts=list(previous)+[{'degree':6,'seconds':seconds,'status':status,'products':n,'limit':limit}]
  if certificate:stats['new_closed']+=1;return {'certificate':certificate}
  if d>=depth:return {'open':True,'attempts':attempts}
  i,j=(0,nv//2) if d%2==0 else (nv//2-1,nv-1)
  node={'i':i,'j':j,'ratio':[1,1]}
  for b in ('equal','above','below'):node[b]=fresh(r.transform(E,nv,i,j,(1,1),b),r.transform(B,nv,i,j,(1,1),b),nv-(b=='equal'),d+1,[])
  return node
 def walk(E,B,nv,node,d):
  if 'certificate' in node:stats['old_closed_kept']+=1;return node
  if 'open' in node:return fresh(E,B,nv,d,node['attempts'])
  i,j,ratio=node['i'],node['j'],node['ratio'];result={'i':i,'j':j,'ratio':ratio}
  for b in ('equal','above','below'):result[b]=walk(r.transform(E,nv,i,j,ratio,b),r.transform(B,nv,i,j,ratio,b),nv-(b=='equal'),node[b],d+1)
  return result
 tree=walk(E,B,nv,old_tree,0);closed,opened=verify_partial(*c.constraints(mode,key,original=True),c.nv(mode),tree);stats.update(closed_leaves=closed,open_leaves=opened)
 return tree,stats
