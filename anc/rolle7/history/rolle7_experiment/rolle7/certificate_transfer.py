"""Transfer an exact identity only by exact equality of used polynomials."""
from collections import defaultdict
from . import multinode as m,jet_hermite as h,polynomial_cone as pc
from .stage12_common import *
def tag(q):return tuple(sorted(q.items()))
def negative(t):return tuple((mon,-c) for mon,c in t)
def source(mode,key,cert,reference):
 E,B=m.constraints(mode,key,original=True);m.verify(mode,key,cert)
 terms=[];requiredE=set();requiredB=set()
 for kind,index,mon,weight in cert['terms']:
  t=tag(E[index] if kind=='E' else ({(0,)*h.module(mode).NV:1} if index==0 else B[index-1]))
  terms.append((kind,t,tuple(mon),weight))
  if kind=='E':requiredE.add(min(t,negative(t)))
  elif index:requiredB.add(t)
 return {'reference':reference,'degree':cert['degree'],'terms':terms,'E':requiredE,'B':requiredB}
def sources():
 groups=defaultdict(list)
 for ref,row in old_rows():
  if row['type']!='certificate':continue
  mode=row['mode'];key=freeze(mode,row['key'])
  groups[(mode,geometry(mode,key))].append(source(mode,key,row['certificate'],ref))
 return groups
def load_templates(path):
 """Load a frozen proposal pool; the final audit rebuilds all source records."""
 def tuples(value):return tuple(tuples(v) for v in value) if isinstance(value,list) else value
 groups={}
 for group in json.loads(path.read_text()):
  templates=[]
  for raw in group['templates']:
   template=dict(raw);template['terms']=tuples(raw['terms']);template['E']={tuples(v) for v in raw['E']};template['B']={tuples(v) for v in raw['B']};templates.append(template)
  groups[group['mode'],tuples(group['geometry'])]=templates
 return groups
def transfer(E,B,nv,templates):
 if not templates:return None,None
 emap={};bmap={tag({(0,)*nv:1}):0}
 for i,q in enumerate(E):
  t=tag(q);emap.setdefault(t,(i,1));emap.setdefault(negative(t),(i,-1))
 etags={min(t,negative(t)) for t in emap};templates=[t for t in templates if t['E']<=etags]
 if not templates:return None,None
 for i,q in enumerate(B):bmap.setdefault(tag(q),i+1)
 btags=set(bmap)
 for template in templates:
  if not template['B']<=btags:continue
  terms=defaultdict(int)
  for kind,t,mon,w in template['terms']:
   i,sign=emap[t] if kind=='E' else (bmap[t],1);terms[kind,i,mon]+=sign*w
  cert={'degree':template['degree'],'terms':[[k,i,list(mon),w] for (k,i,mon),w in terms.items() if w]}
  pc.verify(E,B,nv,cert)
  return cert,template['reference']
 return None,None
