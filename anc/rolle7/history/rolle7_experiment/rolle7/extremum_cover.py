"""Complete ternary ratio covers for the extreme-value envelope.

All branches, including the equality face, are mandatory.  Dividing strictly
positive coordinate monomials after each substitution resolves vanishing
common factors without discarding a boundary ratio branch.
"""
from . import first_extremum as f,extremal_envelope as e,gap_charts as g,polynomial_cone as pc

def primitive_monomial(q):
 if not q:return {}
 powers=tuple(min(m[i] for m in q) for i in range(len(next(iter(q)))))
 return {tuple(a-b for a,b in zip(m,powers)):v for m,v in q.items()}

def constraints(key):
 B,_=f.constraints(key[0],tuple(key[1]));C,_=e.constraints(key[0],tuple(key[1]))
 return list(B)+[{(0,)+m:v for m,v in q.items()} for q in C]

def substitute(B,nv,i,j,ratio,branch):
 return [primitive_monomial(q) for q in g.substitute(B,nv,i,j,ratio,branch)]

def verify(key,tree):
 def visit(B,nv,node):
  if set(node)=={'identity'}:pc.verify([],B,nv,node['identity']);return 1
  if set(node)!={'i','j','ratio','equal','above','below'}:raise ValueError('Incomplete extremum cover')
  i,j,c=node['i'],node['j'],node['ratio']
  if type(i)is not int or type(j)is not int or len(c)!=2 or any(type(x)is not int or x<=0 for x in c):raise ValueError('Invalid ratio split')
  return sum(visit(substitute(B,nv,i,j,c,branch),nv-1 if branch=='equal' else nv,node[branch]) for branch in('equal','above','below'))
 return visit(constraints(key),4,tree)

def search(key,degree=10,seconds=1,depth=2):
 stats={'nodes':0,'numerical_failures':0,'unclosed_leaves':0}
 def visit(B,nv,d):
  stats['nodes']+=1
  for i,q in enumerate(B):
   if not q:return {'identity':{'degree':0,'terms':[['B',i+1,[0]*nv,1]]}}
  cert,status=pc.solve([],B,nv,degree,seconds)
  if status not in(0,2):stats['numerical_failures']+=1
  if cert:return {'identity':cert}
  if d==depth:stats['unclosed_leaves']+=1;return None
  # Resolve distance of first maximum to the quartic cluster, then a
  # comparison of outside quartic gaps.  These are substitutions, not cuts.
  i,j=(0,1) if d==0 else (1,min(3,nv-1))
  if i==j:i=0
  node={'i':i,'j':j,'ratio':[1,1]}
  for branch in('equal','above','below'):
   child=visit(substitute(B,nv,i,j,(1,1),branch),nv-1 if branch=='equal' else nv,d+1)
   if child is None:return None
   node[branch]=child
  return node
 tree=visit(constraints(key),4,0)
 if tree:stats['verified_leaves']=verify(key,tree)
 return tree,stats
