"""Exact certificates using selected products of strict inequalities.

Products are reconstructed from original B indices, never trusted as supplied
polynomials. Positive gcds and positive coordinate factors may be removed.
"""
from collections import defaultdict
from functools import lru_cache
from . import primitive as p,polynomial_cone as pc,multinode as m
from .extremum_cover import primitive_monomial

@lru_cache(maxsize=2048)
def multiplied(a,b):
 return primitive_monomial(p.primitive(p.mul(dict(a),dict(b))))
def product(B,pair):
 if len(pair)!=2 or any(type(i)is not int or not 1<=i<=len(B) for i in pair):raise ValueError('Invalid product provenance')
 return multiplied(tuple(sorted(B[pair[0]-1].items())),tuple(sorted(B[pair[1]-1].items())))
def selection(B,degree,limit=192):
 usable=[(i+1,q,sum(next(iter(q)))) for i,q in enumerate(B) if q and not all(v>=0 for v in q.values())]
 groups=defaultdict(list)
 for a,(i,q,d) in enumerate(usable):
  for j,r,e in usable[a:]:
   if d+e<=degree:groups[tuple(sorted((d,e)))].append((len(q)*len(r),i,j))
 for rows in groups.values():rows.sort()
 chosen=[];polys=[];seen={tuple(sorted(q.items())) for q in B};offset=0
 while len(chosen)<limit and any(offset<len(rows) for rows in groups.values()):
  for key in sorted(groups):
   if offset>=len(groups[key]):continue
   _,i,j=groups[key][offset];q=product(B,(i,j));tag=tuple(sorted(q.items()))
   if not q or all(v>=0 for v in q.values()) or tag in seen:continue
   seen.add(tag);chosen.append([i,j]);polys.append(q)
   if len(chosen)>=limit:break
  offset+=1
 return chosen,polys
def verify(E,B,nv,certificate):
 if set(certificate)!={'products','identity'}:raise ValueError('Malformed product certificate')
 pairs=certificate['products']
 if len({tuple(v) for v in pairs})!=len(pairs):raise ValueError('Duplicate product provenance')
 pc.verify(E,list(B)+[product(B,pair) for pair in pairs],nv,certificate['identity'])
def compact(B,pairs,identity):
 used=sorted({i-len(B)-1 for kind,i,mon,w in identity['terms'] if kind=='B' and i>len(B)})
 remap={old:len(B)+i+1 for i,old in enumerate(used)}
 terms=[[kind,remap[index-len(B)-1] if kind=='B' and index>len(B) else index,mon,w] for kind,index,mon,w in identity['terms']]
 return {'products':[pairs[i] for i in used],'identity':{'degree':identity['degree'],'terms':terms}}
def solve(E,B,nv,degree=6,seconds=2,limit=192,method='primal'):
 for i,q in enumerate(B):
  if not q:
   certificate={'products':[],'identity':{'degree':0,'terms':[['B',i+1,[0]*nv,1]]}};verify(E,B,nv,certificate);return certificate,0,0
 pairs,polys=selection(B,degree,limit)
 searchB=m.numerical_inequalities(list(B)+polys)
 if method=='primal':identity,status=pc.solve_primal(E,searchB,nv,degree,seconds)
 elif method=='dual-ipm':identity,status=pc.solve(E,searchB,nv,degree,seconds,method='highs-ipm')
 else:raise ValueError('Unknown proposal method')
 certificate=compact(B,pairs,identity) if identity else None
 if certificate:verify(E,B,nv,certificate)
 return certificate,status,len(pairs)
