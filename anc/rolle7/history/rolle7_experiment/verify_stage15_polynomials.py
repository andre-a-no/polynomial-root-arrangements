"""Reconstruct all used necessary polynomials independently with SymPy."""
import json,time
from math import gcd
from pathlib import Path
import sympy as s
from rolle7.primitive import constraints
ROOT=Path(__file__).resolve().parent
def primitive(expr,gaps):
 poly=s.Poly(s.expand(expr),*gaps);den,poly=poly.clear_denoms();terms=dict(poly.terms());divisor=gcd(*(int(c) for c in terms.values()))
 return {m:int(c)//divisor for m,c in terms.items()}
def quotient(numerator,denominator,gaps):
 q,r=s.div(s.Poly(s.expand(numerator),*gaps),s.Poly(s.expand(denominator),*gaps));assert r.is_zero
 return q.as_expr()
def main():
 start=time.monotonic();g=s.symbols('g0:5');x=s.Symbol('x');roots=[sum(g[:i]) for i in range(6)];mean=sum(roots)/6
 Q=s.Poly(s.prod(x-r for r in roots),x);H=Q.integrate();D=[Q.diff((x,k)) if k else Q for k in range(6)]
 heights=[s.expand(H.eval(r)) for r in roots];atmean=s.expand(H.eval(mean));common=[]
 for i in (0,2,4):
  for j in (1,3,5):
   if abs(i-j)!=1:common.append((('critical',i,j),quotient(heights[i]-heights[j],(roots[max(i,j)]-roots[min(i,j)])**3,g)))
 for k in range(2,6):
  for i,r in enumerate(roots):common.append((('root_sign',k,i),D[k].eval(r)))
 for k in range(5):common.append((('mean_sign',k),D[k].eval(mean)))
 for i,r in enumerate(roots):common.append((('mean_position',i),mean-r))
 for i,r in enumerate(roots):common.append((('mean_height',i),quotient(atmean-heights[i],(mean-r)**2,g)))
 records=[]
 for index in range(2):
  source=json.loads((ROOT/f'results/stage15/boxes_centered_refined_{index}.json').read_text());tail=source['tail'];mean_sign=source['mean_sign'];locations=[[i for i,c in enumerate(tail) if int(c)==j] for j in range(6)];m=locations[5][0];expected=[];names=[]
  for name,expr in common:
   kind=name[0];sgn=1
   if kind=='root_sign':k,i=name[1:];sgn=(-1)**sum(pos>locations[0][i] for pos in locations[k])
   elif kind=='mean_sign':sgn=(-1)**sum(pos>m for pos in locations[name[1]])
   elif kind=='mean_position':sgn=1 if m>locations[0][name[1]] else -1
   elif kind=='mean_height':
    i=name[1]
    if (mean_sign==1 and i%2==0) or (mean_sign==-1 and i%2==1):continue
    sgn=mean_sign
   expected.append(primitive(sgn*expr,g));names.append(name)
  assert expected==list(constraints(tail,mean_sign));assert len(expected)==42
  records.append({'tail':tail,'mean_sign':mean_sign,'polynomials_checked':len(expected),'constraint_names':names})
  print('symbolically reconstructed',tail,len(expected),'necessary inequalities',flush=True)
 (ROOT/'results/stage15/independent_polynomials.json').write_text(json.dumps({'records':records,'wall_seconds':round(time.monotonic()-start,3)},indent=2)+'\n')
if __name__=='__main__':main()
