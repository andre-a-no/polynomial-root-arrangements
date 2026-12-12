"""Retain previous exact leaves, strengthen open ones, and change ratio cuts."""
from . import refined_cover as r,product_cone as products,square_cone as squares,multinode_confluent as c

def verify(E,B,nv,tree,complete=False):
 if set(tree)=={'certificate'}:products.verify(E,B,nv,tree['certificate']);return 1,0
 if set(tree)=={'square_certificate'}:squares.verify(E,B,nv,tree['square_certificate']);return 1,0
 if set(tree)=={'open','attempts'}:
  if tree['open'] is not True or complete:raise ValueError('Open leaf cannot exclude a class')
  return 0,1
 if set(tree)!={'i','j','ratio','equal','above','below'}:raise ValueError('Missing cover face')
 i,j,ratio=tree['i'],tree['j'],tree['ratio']
 if type(i)is not int or type(j)is not int or not 0<=i<j<nv or len(ratio)!=2 or any(type(v)is not int or v<=0 for v in ratio):raise ValueError('Invalid ratio cut')
 counts=[verify(r.transform(E,nv,i,j,ratio,b),r.transform(B,nv,i,j,ratio,b),nv-(b=='equal'),tree[b],complete) for b in ('equal','above','below')]
 return sum(x for x,y in counts),sum(y for x,y in counts)

def extend(key,old):
 E,B=c.constraints('one',key);verify(E,B,6,old);stats={'old_closed_kept':0,'new_closed':0,'new_splits':0,'systems_attempted':0,'lp_rounds':0,'square_cuts':0};attempts=[]
 def attempt(E,B,nv,path,allow_split):
  stats['systems_attempted']+=1
  cert,history,moment=squares.solve(E,B,nv,degree=4,seconds=3 if allow_split else 2,rounds=6 if allow_split else 4,localizer_limit=64,maxcuts=12)
  stats['lp_rounds']+=len(history);stats['square_cuts']+=sum(v.get('new_cuts',0) for v in history)
  attempts.append({'path':path,'nv':nv,'degree':4,'lp_seconds':3 if allow_split else 2,'max_rounds':6 if allow_split else 4,'history':history,'accepted':bool(cert)})
  if cert:stats['new_closed']+=1;return {'square_certificate':cert}
  if not allow_split:return {'open':True,'attempts':[{'degree':4,'history':history}]}
  # Different from the earlier unit-ratio cuts, and explicit on equality faces.
  i,j=0,nv-1;ratio=[2,1] if sum(b=='above' for b in path)%2==0 else [1,2]
  stats['new_splits']+=1;node={'i':i,'j':j,'ratio':ratio}
  for branch in ('equal','above','below'):
   node[branch]=attempt(r.transform(E,nv,i,j,ratio,branch),r.transform(B,nv,i,j,ratio,branch),nv-(branch=='equal'),path+[branch],False)
  return node
 def walk(E,B,nv,node,path):
  if 'certificate' in node:stats['old_closed_kept']+=1;return node
  if 'open' in node:return attempt(E,B,nv,path,True)
  i,j,ratio=node['i'],node['j'],node['ratio'];out={'i':i,'j':j,'ratio':ratio}
  for b in ('equal','above','below'):out[b]=walk(r.transform(E,nv,i,j,ratio,b),r.transform(B,nv,i,j,ratio,b),nv-(b=='equal'),node[b],path+[b])
  return out
 tree=walk(E,B,6,old,[]);closed,opened=verify(*c.constraints('one',key,original=True),6,tree);stats.update(closed_leaves=closed,open_leaves=opened)
 return tree,stats,attempts
