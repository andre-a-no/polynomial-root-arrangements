"""Transfer the new identities to the stronger common model."""
from . import multinode as m,multinode_confluent as c,jet_hermite as h,certificate_transfer as tr
def equalities_only(mode,key):
 # This is an exact prefilter, not an approximate rejection of a class.
 E,_=h.module(mode).constraints(key);E=list(E);seen={m.eqtag(q) for q in E}
 _,_,markers,first=h.unpack(mode,key);gaps=tuple(v[2] for v in markers)
 for r,subset,sign in m.specifications(mode,key):
  if sign:continue
  q=m.difference(gaps,first,r,subset);tag=m.eqtag(q)
  if q and tag not in seen:seen.add(tag);E.append(q)
 geometry,_=c.unpack(mode,key)
 for r,nodes,sign,kind in c.specifications(mode,key):
  if sign:continue
  q=c.difference(mode,geometry,r,nodes);tag=m.eqtag(q)
  if q and tag not in seen:seen.add(tag);E.append(q)
 return E
def attempt(mode,key,templates):
 if not templates:return None,None,'no_source_geometry'
 E=equalities_only(mode,key);tags={m.eqtag(q) for q in E};selected=[v for v in templates if v['E']<=tags]
 if not selected:return None,None,'equalities_mismatch'
 fullE,B=c.constraints(mode,key);assert E==fullE
 certificate,source=tr.transfer(fullE,B,c.nv(mode),selected)
 if certificate:c.verify(mode,key,certificate)
 return certificate,source,'transferred' if certificate else 'inequalities_mismatch'
