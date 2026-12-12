from pathlib import Path
from fractions import Fraction
from math import gcd
from functools import reduce
import json
from heights_exact import get_cert
from prev_restore44 import signature
from prev_certify_new import bracket_certificate
from controls import verify
import sympy as sp
R=Path(__file__).resolve().parent
def run():
    old={x['word']:x['certificate'] for x in map(json.loads,(R/'results/positive.jsonl').read_text().splitlines())};closed=set();info={}
    for s in (R/'numeric/compact_height.txt').read_text().splitlines():
        w,*z=s.split();r=list(map(int,z))
        if w in closed or w not in old or 'roots' in old[w]:continue
        qr=[1]
        for x in r:qr=[a-x*b for a,b in zip(qr+[0],[0]+qr)]
        co=[(420//(7-i))*v for i,v in enumerate(qr)]+[0];p=sp.Poly.from_list(qr,gens=sp.Symbol('x'),domain=sp.ZZ)
        mm=[]
        for d in range(6):
            mm+=[(Fraction(a),Fraction(b),d) for (a,b),m in p.intervals(eps=sp.Rational(1,2**80))];p=p.diff()
        mm.sort();t,sgn=signature(w)
        if ''.join(str(d) for a,b,d in mm)!=t:continue
        def H(x):
            v=0
            for b in co:v=v*x+b
            return v
        ht=[(H(a),(b-a)*420*r[-1]**6) for a,b,d in mm]
        lo=max(h+e for j,(h,e) in enumerate(ht) if not (sgn>>j)&1)
        hi=min(h-e for j,(h,e) in enumerate(ht) if (sgn>>j)&1)
        if hi<=lo:continue
        # Prefer round integral ordinates for the unscaled primitive.
        c=None
        for step in (10**d for d in range(35,-1,-1)):
            a=lo//(420*step)+1
            if a*420*step<hi:c=Fraction(a*step);break
        if c is None:c=(lo+hi)/840
        level=420*c;arr=[x*level.denominator for x in co];arr[-1]=-level.numerator;div=reduce(gcd,arr);arr=[x//div for x in arr]
        result=bracket_certificate(arr,r[-1],60)
        if not result or result[0]!=w:continue
        old[w]=result[1];closed.add(w);info[w]={'critical_points':r,'integral_level':str(c)}
    (R/'results/height_forms.json').write_text(json.dumps(info,indent=2)+'\n')
    (R/'results/positive.jsonl').write_text(''.join(json.dumps({'word':w,'certificate':old[w]},separators=(',',':'))+'\n' for w in sorted(old)))
    print('compact representations',info,flush=True)
if __name__=='__main__':run()
