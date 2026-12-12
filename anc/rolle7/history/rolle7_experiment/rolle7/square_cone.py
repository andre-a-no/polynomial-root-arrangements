"""Exact mixed strict/nonnegative cones, with moment-matrix separation.

Floating point moment matrices propose rational polynomial squares. Only an
integer identity with at least one STRICT term can exclude a positive point.
No SDP solver is required; finitely many valid square cuts strengthen an LP.
"""
from fractions import Fraction as F
from math import gcd,lcm
from itertools import combinations
import numpy as np
from . import primitive as p,polynomial_cone as pc
from .extremum_cover import primitive_monomial

def square_polynomial(B,nv,spec):
 if set(spec)!={'base','monomial','polynomial'}:raise ValueError('Bad square provenance')
 index=spec['base'];mon=spec['monomial'];terms=spec['polynomial']
 if type(index)is not int or not 0<=index<=len(B):raise ValueError('Bad square base')
 if len(mon)!=nv or any(type(x)is not int or x<0 for x in mon):raise ValueError('Bad square multiplier')
 q={};degree=None
 for exp,weight in terms:
  if len(exp)!=nv or any(type(x)is not int or x<0 for x in exp) or type(weight)is not int or weight==0 or tuple(exp) in q:raise ValueError('Bad square polynomial')
  if degree is None:degree=sum(exp)
  if sum(exp)!=degree:raise ValueError('Inhomogeneous square')
  q[tuple(exp)]=weight
 if not q:raise ValueError('Empty square')
 base={(0,)*nv:1} if index==0 else B[index-1]
 return primitive_monomial(p.primitive(p.mul(p.mul(base,{tuple(mon):1}),p.mul(q,q))))

def verify(E,B,nv,certificate):
 if set(certificate)!={'squares','identity'}:raise ValueError('Bad square certificate')
 squares=[square_polynomial(B,nv,s) for s in certificate['squares']]
 identity=certificate['identity'];strict=any(k=='B' and 0<=i<=len(B) and w>0 for k,i,m,w in identity['terms'])
 if not strict:raise ValueError('No strictly positive term: squares may vanish')
 pc.verify(E,list(B)+squares,nv,identity)

def compact(B,specs,identity):
 used=sorted({i-len(B)-1 for k,i,m,w in identity['terms'] if k=='B' and i>len(B)})
 remap={old:len(B)+j+1 for j,old in enumerate(used)}
 terms=[[k,remap[i-len(B)-1] if k=='B' and i>len(B) else i,m,w] for k,i,m,w in identity['terms']]
 return {'squares':[specs[i] for i in used],'identity':{'degree':identity['degree'],'terms':terms}}

def recover(A,labels,normal,ray,degree):
 from flint import fmpq_mat
 if np.dot(ray,normal)<0:ray=-ray
 for tol in (1e-8,1e-12,0):
  support=np.flatnonzero(abs(ray)>tol).tolist()
  if not support:continue
  M=np.vstack((A[:,support].toarray(),normal[support]));rhs=np.r_[np.zeros(A.shape[0],dtype=np.int64),1]
  keep=np.any(M!=0,axis=1)|(rhs!=0);rr,rank=fmpq_mat(np.column_stack((M[keep],rhs[keep])).tolist()).rref()
  if rank!=len(support):continue
  values=[];good=True
  for j,i in enumerate(support):
   if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
   q=rr[j,len(support)];v=F(int(q.p),int(q.q))
   if labels[i][0]=='B' and v<0:good=False;break
   values.append((i,v))
  if not good:continue
  den=lcm(*(v.denominator for i,v in values));ints=[(i,int(v*den)) for i,v in values];g=gcd(*(v for i,v in ints))
  yield {'degree':degree,'terms':[[labels[i][0],labels[i][1],list(labels[i][2]),v//g] for i,v in ints if v]}

def lp(E,B,nv,degree,specs,seconds):
 import highspy
 from scipy.sparse import diags
 squares=[square_polynomial(B,nv,s) for s in specs];A,labels,_=pc.build(E,list(B)+squares,nv,degree)
 C=A.astype(float);norms=np.maximum(abs(C).max(axis=0).toarray().ravel(),1e-100);C=(C@diags(1/norms)).T.tocsr()
 eq=np.array([k=='E' for k,i,m in labels]);strict=np.array([k=='B' and i<=len(B) for k,i,m in labels]);normal=strict.astype(np.int64)
 model=highspy.HighsLp();model.num_col_=C.shape[1];model.num_row_=C.shape[0];model.col_cost_=np.zeros(C.shape[1]);model.col_lower_=np.full(C.shape[1],-np.inf);model.col_upper_=np.full(C.shape[1],np.inf)
 model.row_lower_=strict.astype(float);model.row_upper_=np.where(eq,0.,np.inf);model.a_matrix_.format_=highspy.MatrixFormat.kRowwise;model.a_matrix_.start_=C.indptr;model.a_matrix_.index_=C.indices;model.a_matrix_.value_=C.data
 solver=highspy.Highs();solver.setOptionValue('output_flag',False);solver.setOptionValue('threads',1);solver.setOptionValue('time_limit',seconds);solver.setOptionValue('presolve','on');solver.setOptionValue('solver','simplex');solver.passModel(model);solver.run();state=solver.getModelStatus()
 info={'rows':A.shape[0],'columns':A.shape[1],'squares':len(specs),'solver_status':str(state)}
 if state==highspy.HighsModelStatus.kOptimal:return None,np.array(solver.getSolution().col_value),info
 if state==highspy.HighsModelStatus.kInfeasible:
  _,has,ray=solver.getDualRay()
  if has:
   for identity in recover(A,labels,normal,np.array(ray),degree):
    certificate=compact(B,specs,identity)
    try:verify(E,B,nv,certificate)
    except ValueError:continue
    return certificate,None,info
  info['reconstruction_failed']=True
 return None,None,info

def localizers(B,nv,degree,limit=128):
 """Deterministic base choices; every omitted localizer is inconclusive."""
 out=[];one={(0,)*nv:1}
 candidates=[(0,one)]+[(i+1,q) for i,q in enumerate(B) if q and sum(next(iter(q)))<=degree-2]
 candidates.sort(key=lambda v:(0 if v[0]==0 else 1,sum(next(iter(v[1]))),len(v[1]),v[0]))
 for index,q in candidates[:limit]:
  d=sum(next(iter(q)));order=(degree-d)//2;extra=degree-d-2*order
  for mon in p.monomials(extra,nv):out.append((index,mon,q,p.monomials(order,nv)))
 return out

def separate(B,nv,degree,point,existing,limit=128,maxcuts=12):
 basis=p.monomials(degree,nv);lookup={m:i for i,m in enumerate(basis)};point=np.asarray(point,dtype=float);point=point/max(1.,float(np.max(abs(point))))
 seen={tuple(sorted(square_polynomial(B,nv,s).items())) for s in existing};proposals=[];diagnostics=[]
 for index,extra,q,monomials in localizers(B,nv,degree,limit):
  matrix=np.zeros((len(monomials),len(monomials)))
  for i,mi in enumerate(monomials):
   for j in range(i,len(monomials)):
    mj=monomials[j];value=sum(float(c)*point[lookup[tuple(a+b+d+e for a,b,d,e in zip(mi,mj,extra,exp))]] for exp,c in q.items());matrix[i,j]=matrix[j,i]=value
  eigen,vectors=np.linalg.eigh(matrix);scale=max(1e-15,float(np.max(abs(matrix))))
  if eigen[0]>=-1e-8*scale:continue
  for pos in range(min(2,len(eigen))):
   if eigen[pos]>=-1e-8*scale:continue
   vector=vectors[:,pos];weights=np.rint(vector/max(abs(vector))*10000).astype(int);g=gcd(*(int(v) for v in weights));weights//=g
   spec={'base':index,'monomial':list(extra),'polynomial':[[list(m),int(w)] for m,w in zip(monomials,weights) if w]}
   poly=square_polynomial(B,nv,spec);tag=tuple(sorted(poly.items()))
   # Removing a common monomial lowers degree. Lift back by that factor for
   # evaluation at homogeneous moments, and remember the corresponding column.
   pd=sum(next(iter(poly))) if poly else 0;evals=[]
   for lift in p.monomials(degree-pd,nv):evals.append(sum(float(c)*point[lookup[tuple(a+b for a,b in zip(m,lift))]] for m,c in poly.items()))
   negativity=min(evals,default=0)/max(1.,sum(abs(c) for c in poly.values()))
   if negativity>=-1e-12 or tag in seen:continue
   seen.add(tag);proposals.append((negativity,spec));diagnostics.append({'base':index,'minimum_eigenvalue_scaled':float(eigen[pos]/scale),'negative_square_moment':float(negativity)})
 order=sorted(range(len(proposals)),key=lambda i:proposals[i][0])[:maxcuts]
 return [proposals[i][1] for i in order],[diagnostics[i] for i in order]

def exact_moment(E,B,nv,degree,specs,point):
 """Optional exact certificate of feasibility of this finite LP relaxation."""
 from .primal_cache import propose_point,feasible
 # Original strict cone only: extra square inequalities can be non-strict.
 A,labels,_=pc.build(E,B,nv,degree);candidate=propose_point(point,A,labels)
 if candidate is None:return None
 assert feasible(A,labels,candidate)
 return {'degree':degree,'values':candidate,'scope':'original_strict_cone_without_square_cuts'}

def solve(E,B,nv,degree=4,seconds=5,rounds=6,localizer_limit=128,maxcuts=12,save_moment=False,initial_squares=None):
 specs=list(initial_squares or []);history=[];moment=None
 for i,q in enumerate(B):
  if not q:
   certificate={'squares':[],'identity':{'degree':0,'terms':[['B',i+1,[0]*nv,1]]}};verify(E,B,nv,certificate);return certificate,history,None
 for iteration in range(rounds):
  certificate,point,info=lp(E,B,nv,degree,specs,seconds);info['iteration']=iteration
  if certificate:history.append(info);return certificate,history,moment
  if point is None:history.append(info);break
  if save_moment and moment is None:moment=exact_moment(E,B,nv,degree,specs,point)
  fresh,diagnostics=separate(B,nv,degree,point,specs,localizer_limit,maxcuts);info.update(new_cuts=len(fresh),diagnostics=diagnostics);history.append(info)
  if not fresh:break
  specs.extend(fresh)
 if history:history[-1]['square_specs_for_next_round']=specs
 return None,history,moment
