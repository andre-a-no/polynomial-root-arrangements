"""Independent reconstruction of local obstructions using homogeneous gradients.

Does not import the circuit search module. F(q) is reconstructed as
sum q_j * integral_0^1 partial_j F(s*q) ds. This differs from the
searcher's first-variable monomial allocation. Four-by-four minors are
computed by recursive Laplace expansion over rational intervals.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor
import json,hashlib,time
import sympy as s
from verify_stage16_tree import verify as verify_tree
ROOT=Path(__file__).resolve().parent

def plus(a,b):return a[0]+b[0],a[1]+b[1]
def times(a,b):
 vals=[x*y for x in a for y in b];return min(vals),max(vals)
def scale(a,k):return times(a,(F(k),F(k)))
def power(a,k):
 if not k:return F(1),F(1)
 vals=[x**k for x in a]
 if k%2==0 and a[0]<=0<=a[1]:vals.append(F(0))
 return min(vals),max(vals)
def add_all(vals):
 out=F(0),F(0)
 for v in vals:out=plus(out,v)
 return out
def evalpoly(poly,variables,intervals):
 terms=[]
 for exp,c in s.Poly(s.expand(poly),*variables).terms():
  value=F(c),F(c)
  for box,k in zip(intervals,exp):value=times(value,power(box,k))
  terms.append(value)
 return add_all(terms)
def det(M):
 if len(M)==1:return M[0][0]
 return add_all(scale(times(v,det([row[:j]+row[j+1:] for row in M[1:]])),(-1)**j) for j,v in enumerate(M[0]))

def coefficients(roots):
 es=[]
 for k in range(1,5):
  terms=[]
  for combo in combinations(roots,k):
   v=(F(1),F(1))
   for x in combo:v=times(v,x)
   terms.append(scale(v,(-1)**k))
  es.append(add_all(terms))
 es[1]=plus(es[1],(F(2,3),)*2);es[3]=plus(es[3],(-F(1,21),)*2)
 return es

def independent_circuit(tail,mean_sign,roots,indices):
 t=s.Symbol('t');q=s.symbols('a B c D');a,B,c,D=q
 R=t**4+a*t**3+(B-s.Rational(2,3))*t**2+c*t+D+s.Rational(1,21)
 Q=s.expand((t*t-1)*R);H=s.integrate(Q,t);m=-s.Rational(1,6)*a
 residual=s.expand(s.diff(Q,t,2)-30*R)
 assert residual.subs(dict.fromkeys(q,0))==0
 pos={};used=[0]*6
 for k,ch in enumerate(tail):j=int(ch);pos[j,used[j]]=k;used[j]+=1
 def sg(order,at):return (-1)**sum(v>at for (derivative,index),v in pos.items() if derivative==order)
 params=coefficients(roots);A=[]
 for j,r in enumerate(roots):
  row=[evalpoly(s.diff(residual,x),(t,),[r]) for x in q]
  assert s.expand(sum(s.diff(residual,x)*x for x in q)-residual)==0
  A.append([scale(v,sg(2,pos[0,j+1])) for v in row])
 expressions=[H.subs(t,-1)-H.subs(t,1),H.subs(t,-1)-H.subs(t,m) if mean_sign==-1 else H.subs(t,m)-H.subs(t,1),sg(1,pos[5,0])*s.diff(Q,t).subs(t,m),sg(3,pos[5,0])*s.diff(Q,t,3).subs(t,m)]
 for z in expressions:
  row=[s.S(0)]*4
  for exp,c0 in s.Poly(s.expand(z),*q).terms():
   degree=sum(exp);assert degree>0
   for j,k in enumerate(exp):
    if k:
     ex=list(exp);ex[j]-=1;row[j]+=c0*s.Rational(k,degree)*s.prod(x**e for x,e in zip(q,ex))
  assert s.expand(sum(x*v for x,v in zip(q,row))-z)==0
  A.append([evalpoly(z,q,params) for z in row])
 M=[A[i] for i in indices];cofactors=[scale(det(M[:j]+M[j+1:]),(-1)**j) for j in range(5)]
 assert all(a>0 for a,b in cofactors) or all(b<0 for a,b in cofactors),'Independent circuit failed'
 return cofactors

def verify_record(rec):
 path=ROOT/rec['source_file'];raw=path.read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['source_sha256'];source=json.loads(raw)
 assert (source['tail'],source['mean_sign'])==(rec['tail'],rec['mean_sign']);counts,remaining=verify_tree(source)
 assert counts==rec['source_counts'] and len(remaining)==rec['closed_open_boxes']
 hull=[tuple(F(v) for v in pair) for pair in rec['root_hull_t_coordinates']];N=source['grid']
 for leaf in remaining:
  assert leaf['reason']=={'kind':'open'}
  for j,(a,b) in enumerate(hull):assert a<=F(2*leaf['box'][0][j],N)-1<=F(2*leaf['box'][1][j],N)-1<=b
 minors=independent_circuit(rec['tail'],rec['mean_sign'],hull,rec['circuit_indices'])
 return {'index':rec['index'],'closed_boxes':len(remaining),'independent_minor_intervals':[[str(a),str(b)] for a,b in minors]}

def main():
 start=time.monotonic();p=ROOT/'results/stage17/boundary_certificates.json';data=json.loads(p.read_text())
 with ProcessPoolExecutor(max_workers=8) as pool:rows=list(pool.map(verify_record,data['records']))
 out={'records':rows,'complete_classes':len(rows),'closed_boxes':sum(r['closed_boxes'] for r in rows),'certificate_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'elapsed_seconds':time.monotonic()-start}
 (ROOT/'results/stage17/boundary_independent_check.json').write_text(json.dumps(out,indent=2)+'\n');print('VERIFIED',len(rows),'classes',out['closed_boxes'],'boxes',out['elapsed_seconds'],'seconds')
if __name__=='__main__':main()
