"""Complete ternary covers for refined systems with equalities and signs."""
from . import gap_charts as g,extremum_cover as old,polynomial_cone as pc,multinode as m,multinode_confluent as c
def transform(polys,nv,i,j,ratio,branch):return [old.primitive_monomial(q) for q in g.substitute(polys,nv,i,j,ratio,branch)]
def verify_system(E,B,nv,tree):
 if set(tree)=={'identity'}:pc.verify(E,B,nv,tree['identity']);return 1
 if set(tree)!={'i','j','ratio','equal','above','below'}:raise ValueError('Incomplete refined cover')
 i,j,ratio=tree['i'],tree['j'],tree['ratio']
 if type(i)is not int or type(j)is not int or len(ratio)!=2 or any(type(x)is not int or x<=0 for x in ratio):raise ValueError('Bad split')
 return sum(verify_system(transform(E,nv,i,j,ratio,b),transform(B,nv,i,j,ratio,b),nv-1 if b=='equal' else nv,tree[b]) for b in ('equal','above','below'))
def verify(mode,key,tree):return verify_system(*c.constraints(mode,key,original=True),c.nv(mode),tree)
def search_system(E,B,nv,degree=5,seconds=.4,depth=1,force_split=False):
 stats={'nodes':0,'closed_leaves':0,'open_leaves':0,'numerical_failures':0};partial=[]
 def visit(E,B,nv,d,path):
  stats['nodes']+=1;cert=None;status=2
  for i,q in enumerate(B):
   if not q:cert={'degree':0,'terms':[['B',i+1,[0]*nv,1]]};break
  if not cert and not(force_split and d==0):cert,status=pc.solve(E,m.numerical_inequalities(B),nv,degree,seconds)
  if status not in(0,2):stats['numerical_failures']+=1
  if cert:
   pc.verify(E,B,nv,cert);stats['closed_leaves']+=1;partial.append({'path':path,'identity':cert});return {'identity':cert}
  if d>=depth:stats['open_leaves']+=1;return None
  i,j=0,nv-1;node={'i':i,'j':j,'ratio':[1,1]};complete=True
  for branch in ('equal','above','below'):
   child=visit(transform(E,nv,i,j,(1,1),branch),transform(B,nv,i,j,(1,1),branch),nv-1 if branch=='equal' else nv,d+1,path+[branch]);complete &= child is not None;node[branch]=child
  return node if complete else None
 tree=visit(E,B,nv,0,[])
 if tree:stats['verified_leaves']=verify_system(E,B,nv,tree)
 return tree,stats,partial
def search(mode,key,degree=5,seconds=.4,depth=1):return search_system(*c.constraints(mode,key),c.nv(mode),degree,seconds,depth)
