"""Three arbitrary moving derivative roots with one common septic polynomial."""
from functools import lru_cache
from fractions import Fraction
from . import primitive as p,extrema_marker as one,anchor_model as am
NV=8
BASE_TYPES=(((2,1),(4,0),(5,0)),((2,2),(4,1),(5,0)),((1,1),(1,2),(1,4)))
TYPES=tuple(sorted(set(BASE_TYPES)|{tuple(sorted((j,6-j-i) for j,i in types)) for types in BASE_TYPES}))
def freeze(key):return key[0],tuple(key[1]),tuple((v[0],v[1],v[2],v[3],tuple(v[4])) for v in key[2]),tuple(key[3])
def reflected(key):
 tail,z,markers,perm=freeze(key);tail,z=am.reflected((tail,z))
 transformed=[(j,6-j-i,4-gap,-side,tuple((-1)**(k+1)*v for k,v in enumerate(sg))) for j,i,gap,side,sg in markers]
 order=sorted(range(3),key=lambda i:transformed[i][:2]);inverse={v:i for i,v in enumerate(order)}
 return tail,z,tuple(transformed[i] for i in order),tuple(inverse[i] for i in perm[::-1])
def canon(key):key=freeze(key);return min(key,reflected(key))
def signatures(word,independent=False):
 if not independent and am.signature(word)[0]>am.signature(word)[0][::-1]:word=word[::-1]
 base={k[2:4]:k for k in one.signatures(word)};pos=[[i for i,c in enumerate(word) if c==str(j)] for j in range(7)]
 for types in TYPES:
  tail,z=base[types[0]][:2];markers=tuple(tuple(base[t][2:]) for t in types);perm=tuple(sorted(range(3),key=lambda k:pos[types[k][0]][types[k][1]]))
  key=(tail,z,markers,perm);yield canon(key) if independent else key
def geometry_key(key):return tuple(v[2] for v in key[2]),key[3]
def convert(poly):
 d=poly.to_dict()
 if any(mon[-1] for mon in d):raise ValueError('Unevaluated x')
 raw=p.primitive({tuple(int(a) for a in mon[:-1]):Fraction(int(c.p),int(c.q)) for mon,c in d.items()})
 if raw:
  common=tuple(min(mon[i] for mon in raw) for i in range(NV));raw={tuple(a-b for a,b in zip(mon,common)):c for mon,c in raw.items()}
 return raw
@lru_cache(maxsize=16)
def model(gaps,perm):
 from flint import fmpq_mpoly_ctx
 ctx=fmpq_mpoly_ctx.get(tuple('t'+str(i) for i in range(NV))+('x',));*G,x=ctx.gens();zero=ctx.constant(0);labels=[('end',0)]
 for k in range(5):
  labels.extend(('marker',i) for i in perm if gaps[i]==k);labels.append(('root',k) if k<4 else ('end',1))
 coords=[zero]
 for g in G:coords.append(coords[-1]+g)
 R=[None]*4;M=[None]*3
 for (kind,i),v in zip(labels,coords):
  if kind=='root':R[i]=v
  elif kind=='marker':M[i]=v
 T=coords[-1];Q=ctx.constant(1)
 for r in R:Q*=x-r
 H=Q.integral('x').integral('x').integral('x');at=lambda f,t:f.compose(*G,t);A=-at(H.derivative('x'),T)/T;P=H+A*x*x/2
 D=[P]
 for _ in range(6):D.append(D[-1].derivative('x'))
 assert at(D[1],zero)==at(D[1],T)==0 and D[3]==Q
 nodes=[zero]+R+[sum(R,zero)/4]+M+[T];inner=D[1]/(x*(x-T));B=[];names=[]
 def add(q,name):B.append(convert(q));names.append(name)
 add(-A,('fixed',));add(at(D[2],T),('fixed',))
 for i,node in enumerate(nodes[1:-1],1):
  add(at(inner,node),('jet',i,1));add(at(D[2],node),('jet',i,2))
  for j in range(3,7):
   if (i in range(1,5) and j==3) or (i==5 and j==6):continue
   add(at(D[j],node),('jet',i,j))
 for i,node in enumerate(M):add(node-nodes[5],('side',i))
 heights=[at(P,v) for v in nodes]
 for i in range(10):
  for k in range(i+1,10):
   power=3 if(i,k)==(0,9) else 2 if i==0 or k==9 else 1
   add((heights[k]-heights[i])/(nodes[k]-nodes[i])**power,('height',i,k,power))
 for poly in (inner,inner.compose(*G,T-x)):
  for k in range(4):add((-1)**k*ctx.from_dict({mon[:-1]+(0,):c for mon,c in poly.to_dict().items() if mon[-1]==k}),('fixed',))
 coeff=[ctx.from_dict({mon[:-1]+(0,):c for mon,c in H.to_dict().items() if mon[-1]==i}) for i in range(8)]
 return ctx,coeff,nodes,B,names
def geometry(gaps,perm):return model(gaps,perm)[:3]
def jets_and_order(key):
 tail,z,markers,perm=freeze(key);pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(4)];mean=pos[3][0]
 jets=[(1,0,-1,1,-1,1,-1)]
 for i in range(4):jets.append(tuple(z[3*i:3*i+3])+(0,)+tuple((-1)**sum(v>pos[0][i] for v in pos[j]) for j in range(1,4)))
 jets.append(tuple(z[12:15])+tuple((-1)**sum(v>mean for v in pos[j]) for j in range(3))+(0,))
 jets.extend(v[4] for v in markers);jets.append((-1,0,1,1,1,1,1))
 def order(i,k):
  if i==0 or k==9:return 1
  if k>=6:
   marker=k-6
   if i>=6:return 1 if perm.index(i-6)<perm.index(marker) else -1
   if i==5:return markers[marker][3]
   return 1 if markers[marker][2]>=i else -1
  if k==5:return 1 if mean>pos[0][i-1] else -1
  return 1
 return jets,order
def constraints(key):
 key=freeze(key);_,_,markers,perm=key
 if len(markers)!=3 or sorted(perm)!=[0,1,2]:raise ValueError('Bad triple')
 jets,order=jets_and_order(key);_,_,_,polys,names=model(*geometry_key(key));E=[];B=[];seen=set()
 for q,name in zip(polys,names):
  kind=name[0];sign=1
  if kind=='jet':
   i,j=name[1:];sign=jets[i][j]
   if not sign:E.append(q);continue
   if j==1:sign=-sign
  elif kind=='side':sign=markers[name[1]][3]
  elif kind=='height':
   i,k,power=name[1:]
   if jets[i][0]==jets[k][0]:continue
   sign=jets[k][0]*(order(i,k) if power%2 else 1)
  q=p.scale(q,sign);tag=tuple(sorted(q.items()))
  if tag not in seen:seen.add(tag);B.append(q)
 if len(E)!=3:raise ValueError('Missing root equation')
 return E,B
