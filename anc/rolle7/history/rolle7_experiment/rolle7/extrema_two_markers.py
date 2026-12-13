"""Two independent moving markers sharing both extreme stationary points."""
from functools import lru_cache
from fractions import Fraction as F
from . import primitive as p,polynomial_cone as pc,anchor_model as am,extrema_marker as one
NV=7
PAIRS=(((2,2),(4,1)),((2,1),(4,1)),((2,3),(4,1)),((1,1),(1,4)),((2,1),(2,3)))

def signatures(word):
 base={k[2:4]:k for k in one.signatures(word)};pos=[[i for i,c in enumerate(word) if c==str(j)] for j in range(7)];out=[]
 for pair in PAIRS:
  keys=[base[tag] for tag in pair];tail,z=keys[0][:2];markers=tuple(tuple(k[2:]) for k in keys);first=int(pos[pair[1][0]][pair[1][1]]<pos[pair[0][0]][pair[0][1]])
  out.append((tail,z,markers,first))
 return out

def freeze(key):return key[0],tuple(key[1]),tuple((v[0],v[1],v[2],v[3],tuple(v[4])) for v in key[2]),key[3]
def reflected(key):
 tail,z,markers,first=freeze(key);t,zz=am.reflected((tail,z))
 reflected=[(j,6-j-i,4-gap,-side,tuple((-1)**(k+1)*v for k,v in enumerate(sg))) for j,i,gap,side,sg in markers];perm=sorted(range(2),key=lambda i:reflected[i][:2])
 return t,zz,tuple(reflected[i] for i in perm),perm.index(1-first)
def canon(key):
 k=freeze(key);return min(k,reflected(k))

def convert(poly):
 d=poly.to_dict()
 if any(m[-1] for m in d):raise ValueError('Unevaluated x')
 out=p.primitive({tuple(int(i) for i in m[:-1]):F(int(c.p),int(c.q)) for m,c in d.items()})
 if out:
  common=tuple(min(m[i] for m in out) for i in range(NV));out={tuple(a-b for a,b in zip(m,common)):v for m,v in out.items()}
 return out

@lru_cache(maxsize=16)
def model(gaps,first):
 if any(g not in range(5) for g in gaps) or first not in(0,1):raise ValueError('Invalid marker geometry')
 from flint import fmpq_mpoly_ctx
 ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i) for i in range(NV))+('x',));*G,x=ctx.gens();zero=ctx.constant(0);u=ctx.constant(1)
 labels=[('end',0)]
 for k in range(5):
  for i in(first,1-first):
   if gaps[i]==k:labels.append(('point',i))
  labels.append(('root',k) if k<4 else('end',1))
 coords=[zero]
 for g in G:coords.append(coords[-1]+g)
 R=[None]*4;ts=[None]*2;T=None
 for (kind,i),v in zip(labels,coords):
  if kind=='root':R[i]=v
  elif kind=='point':ts[i]=v
  elif i==1:T=v
 mu=sum(R,zero)/4;Q=u
 for r in R:Q*=x-r
 H=Q.integral('x').integral('x').integral('x');at=lambda f,t:f.compose(*G,t);A=-at(H.derivative('x'),T)/T;P=H+A*x*x/2;D=[P]
 for _ in range(6):D.append(D[-1].derivative('x'))
 assert at(D[1],zero)==0 and at(D[1],T)==0 and D[3]==Q
 inner=D[1]/(x*(x-T));B=[];names=[]
 def add(q,name):B.append(convert(q));names.append(name)
 add(-A,('fixed',));add(at(D[2],T),('fixed',));nodes=R+[mu]+ts
 for i,node in enumerate(nodes):
  add(at(inner,node),('derivative',i,1));add(at(D[2],node),('derivative',i,2))
 for i,t in enumerate(ts):
  for k in range(3,7):add(at(D[k],t),('derivative',i+5,k))
  add(t-mu,('mean_order',i))
 points=[zero]+nodes+[T];heights=[at(P,v) for v in points]
 for i in range(9):
  for j in range(i+1,9):
   power=3 if(i,j)==(0,8) else 2 if i==0 or j==8 else 1
   add((heights[j]-heights[i])/(points[j]-points[i])**power,('height',i,j,power))
 for poly in(inner,inner.compose(*G,T-x)):
  for k in range(4):
   terms={m[:-1]+(0,):v for m,v in poly.to_dict().items() if m[-1]==k};add((-1)**k*ctx.from_dict(terms),('fixed',))
 for j in range(1,4):
  for i,node in enumerate(R):add(at(D[3+j],node),('tail_root',j,i))
 for j in range(3):add(at(D[3+j],mu),('tail_mean',j))
 return B,names

def constraints(key):
 tail,z,markers,first=freeze(key)
 if len(markers)!=2 or len(z)!=15 or any(s not in(-1,1) for s in z):raise ValueError('Invalid two-marker key')
 for j,i,gap,side,sg in markers:
  if (j,i) not in one.TYPES or side not in(-1,1) or len(sg)!=7 or sg[j]!=0 or any(v not in(-1,1) for k,v in enumerate(sg) if k!=j):raise ValueError('Invalid moving marker')
 gaps=tuple(v[2] for v in markers);base,names=model(gaps,first);pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(4)];mean=pos[3][0]
 hs=(1,)+tuple(z[3*i] for i in range(5))+tuple(v[4][0] for v in markers)+(-1,)
 def order(i,k):
  if i==0 or k==8:return 1
  if k>=6:
   point=k-6
   if i>=6:return 1 if first==i-6 else -1
   if i==5:return markers[point][3]
   return 1 if gaps[point]>=i else -1
  if k==5:return 1 if mean>pos[0][i-1] else -1
  return 1
 E=[];B=[];seen=set()
 for q,name in zip(base,names):
  kind=name[0];sign=1;eq=False
  if kind=='derivative':
   node,j=name[1:]
   if node>=5:eq=j==markers[node-5][0];sign=markers[node-5][4][j]
   else:sign=z[3*node+j]
   if j==1:sign=-sign
  elif kind=='mean_order':sign=markers[name[1]][3]
  elif kind=='height':
   i,k,power=name[1:]
   if hs[i]==hs[k]:continue
   sign=hs[k]*(order(i,k) if power%2 else 1)
  elif kind=='tail_root':
   j,i=name[1:];sign=(-1)**sum(r>pos[0][i] for r in pos[j])
  elif kind=='tail_mean':sign=(-1)**sum(r>mean for r in pos[name[1]])
  if eq:E.append(q);continue
  q=p.scale(q,sign);tag=tuple(sorted(q.items()))
  if tag not in seen:seen.add(tag);B.append(q)
 if len(E)!=2:raise ValueError('Missing marker equations')
 return E,B

def verify(key,cert):pc.verify(*constraints(key),NV,cert)
def solve(key,degree=6,seconds=2,primal=False):return (pc.solve_primal if primal else pc.solve)(*constraints(key),NV,degree,seconds)
