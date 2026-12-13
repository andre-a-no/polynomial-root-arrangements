"""Exact feasible-moment reuse; only polynomial identities exclude words."""
from collections import defaultdict
from fractions import Fraction
from math import lcm,gcd
import numpy as np
from . import polynomial_cone as pc
from . import cached_cone_matrix as matrix_cache
POINTS=defaultdict(list)
def feasible(A,labels,point):
 if len(point)!=A.shape[0] or any(type(v)is not int for v in point):return False
 # Bound every dot product before allowing an int64 sparse multiplication.
 maxa=max(abs(int(A.data.min())),abs(int(A.data.max()))) if A.nnz else 0;maxp=max(map(abs,point),default=0);width=int(np.diff(A.indptr).max(initial=0))
 if maxa*maxp*int(width)<2**63 and maxp<2**63:
  values=A.T@np.asarray(point,dtype=np.int64)
  return all(v==0 if kind=='E' else v>0 for v,(kind,i,mon) in zip(values,labels))
 floating=A.T@np.asarray(point,dtype=float);scale=max(1.,max(abs(floating),default=1.))
 if any(abs(v)>1e-9*scale if kind=='E' else v<=0 for v,(kind,i,mon) in zip(floating,labels)):return False
 for j,(kind,i,mon) in enumerate(labels):
  value=sum(int(A.data[k])*point[int(A.indices[k])] for k in range(A.indptr[j],A.indptr[j+1]))
  if (value!=0 if kind=='E' else value<=0):return False
 return True
def propose_point(values,A,labels):
 if not np.all(np.isfinite(values)):return None
 for denominator in (10**6,10**9):
  point=[round(float(v)*denominator) for v in values]
  if feasible(A,labels,point):
   d=gcd(*point);return [v//d for v in point]
 fractions=[Fraction(float(v)).limit_denominator(10000) for v in values];den=lcm(*(v.denominator for v in fractions));point=[int(v*den) for v in fractions]
 if max(map(abs,point),default=0).bit_length()<512 and feasible(A,labels,point):
  d=gcd(*point);return [v//d for v in point]
 return None
def solve(E,B,nv,degree,seconds,geometry):
 import highspy
 from scipy.sparse import diags
 A,labels,bounds=matrix_cache.build(E,B,nv,degree);points=POINTS[(nv,degree,geometry)]
 for i,point in enumerate(points):
  if feasible(A,labels,point):points.insert(0,points.pop(i));return None,2,True
 C=A.astype(float);norms=np.maximum(abs(C).max(axis=0).toarray().ravel(),1e-100);C=(C@diags(1/norms)).T.tocsr();eq=np.array([k=='E' for k,i,mon in labels])
 lp=highspy.HighsLp();lp.num_col_=C.shape[1];lp.num_row_=C.shape[0];lp.col_cost_=np.zeros(C.shape[1]);lp.col_lower_=np.full(C.shape[1],-np.inf);lp.col_upper_=np.full(C.shape[1],np.inf)
 lp.row_lower_=np.where(eq,0.,1.);lp.row_upper_=np.where(eq,0.,np.inf);lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=C.indptr;lp.a_matrix_.index_=C.indices;lp.a_matrix_.value_=C.data
 solver=highspy.Highs();solver.setOptionValue('output_flag',False);solver.setOptionValue('threads',1);solver.setOptionValue('time_limit',seconds);solver.setOptionValue('presolve','on');solver.setOptionValue('solver','simplex');solver.passModel(lp);solver.run();state=solver.getModelStatus()
 if state==highspy.HighsModelStatus.kOptimal:
  point=propose_point(solver.getSolution().col_value,A,labels)
  if point is not None and point not in points:points.insert(0,point);del points[8:]
  return None,2,False
 if state==highspy.HighsModelStatus.kInfeasible:
  # Retain the existing, independently checked reconstruction path.
  cert,status=pc.solve_primal(E,B,nv,degree,seconds);return cert,status,False
 return None,4,False
