"""Independent symbolic reconstruction for the frozen stage25 condition plan."""
from pathlib import Path
import json,hashlib,time
import sympy as s
from verify_stage15_polynomials import primitive,quotient
from rolle7.primitive import constraints
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/stage25'
def main():
 if not __debug__:raise RuntimeError('Use Python without -O/-OO')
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
 common=[(name,primitive(expr,g)) for name,expr in common];records=[]
 for row in json.loads((OUT/'condition_plan.json').read_text())['rows']:
  tail=row['tail'];mean_sign=row['mean_sign'];locations=[[i for i,c in enumerate(tail) if int(c)==j] for j in range(6)];m=locations[5][0];expected=[]
  for name,poly in common:
   kind=name[0];sgn=1
   if kind=='root_sign':k,i=name[1:];sgn=(-1)**sum(pos>locations[0][i] for pos in locations[k])
   elif kind=='mean_sign':sgn=(-1)**sum(pos>m for pos in locations[name[1]])
   elif kind=='mean_position':sgn=1 if m>locations[0][name[1]] else -1
   elif kind=='mean_height':
    i=name[1]
    if (mean_sign==1 and i%2==0) or (mean_sign==-1 and i%2==1):continue
    sgn=mean_sign
   expected.append({powers:sgn*c for powers,c in poly.items()})
  assert expected==list(constraints(tail,mean_sign)) and len(expected)==42
  assert all(len({sum(m) for m in q})==1 for q in expected)
  payload=json.dumps([sorted(q.items()) for q in expected],separators=(',',':')).encode()
  records.append({'index':row['index'],'tail':tail,'mean_sign':mean_sign,'polynomials_checked':42,'sha256':hashlib.sha256(payload).hexdigest()})
 result={'records':records,'models':len(records),'polynomials_checked':42*len(records),'wall_seconds':round(time.monotonic()-start,3)}
 path=OUT/'independent_polynomials.json'
 if path.exists():
  saved=json.loads(path.read_text())
  assert all(saved[k]==result[k] for k in ('records','models','polynomials_checked'))
 else:path.write_text(json.dumps(result,indent=2)+'\n')
 print({k:v for k,v in result.items() if k!='records'})
if __name__=='__main__':main()
