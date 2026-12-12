"""Find exact two-monomial square obstructions in saved feasible LP moments."""
from itertools import combinations
from math import gcd
from rolle7.stage13_common import ROOT,freeze
from rolle7 import primitive as p,polynomial_cone as pc,multinode_confluent as c,primal_cache as cache,square_cone as sq
import json
OUT=ROOT/'results/stage14'
def diagnose(E,B,nv,degree,values):
 A,labels,_=pc.build(E,B,nv,degree)
 if not cache.feasible(A,labels,values):raise ValueError('Moment vector fails exact inequalities')
 lookup=dict(zip(p.monomials(degree,nv),values));answer=None
 for base,extra,q,monomials in sq.localizers(B,nv,degree,128):
  def moment(a,b):return sum(coeff*lookup[tuple(i+j+k+l for i,j,k,l in zip(a,b,extra,m))] for m,coeff in q.items())
  for u,v in combinations(monomials,2):
   a,b,d=moment(u,u),moment(u,v),moment(v,v);det=a*d-b*b
   if a>0 and det<0:
    g=gcd(a,b);weights=(b//g,-a//g);value=(weights[0]**2*a+2*weights[0]*weights[1]*b+weights[1]**2*d)
    assert value<0
    return {'base':base,'extra':list(extra),'monomials':[list(u),list(v)],'minor':[a,b,d],'determinant':det,'square_weights':list(weights),'negative_square_value':value}
 return None
def main():
 records=[];seen=set()
 for pattern in ('pairs_d4_[0-9].jsonl','pairs_d4_deep_[0-9].jsonl'):
  for f in sorted(OUT.glob(pattern)):
   for i,line in enumerate(f.read_text().splitlines()):
    r=json.loads(line)
    if not r.get('moment') or r['stage13_index'] in seen:continue
    seen.add(r['stage13_index']);E,B=c.constraints('two',freeze('two',r['key']),original=True);moment=r['moment'];obstruction=diagnose(E,B,7,moment['degree'],moment['values'])
    records.append({'source_reference':str(f.relative_to(ROOT))+':'+str(i),'stage13_index':r['stage13_index'],'exact_feasible':True,'square_obstruction':obstruction})
 result={'exact_feasible_systems':len(records),'negative_square_obstructions':sum(r['square_obstruction'] is not None for r in records),'records':records}
 (OUT/'moment_diagnostics.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='records'}))
if __name__=='__main__':main()
