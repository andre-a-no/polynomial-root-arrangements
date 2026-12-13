"""Independently match ordered real roots using rational root isolation."""
from pathlib import Path
import json
import sympy as sp

def check_all(records):
    x=sp.symbols('x')
    for row in records:
        w=row['word']; cert=row['certificate']; q=cert['denominator']
        boundaries=[sp.Rational(v,q) for v in cert['boundaries']]
        p=(sp.Poly(sp.prod(x-r for r in cert['roots']),x) if 'roots' in cert
           else sp.Poly.from_list(cert['coefficients'],gens=x,domain=sp.ZZ))
        for d in range(7):
            intervals=p.intervals(eps=sp.Rational(1,2**60))
            cells=[(boundaries[i],boundaries[i+1]) for i,c in enumerate(w) if c==str(d)]
            assert len(intervals)==len(cells)==7-d
            for ((l,h),mult),(a,b) in zip(intervals,cells):
                assert mult==1 and a<l<=h<b,(w,d,a,b,l,h)
            p=p.diff()
    return len(records)
if __name__=='__main__':
    root=Path(__file__).resolve().parent
    records=[json.loads(s) for s in (root/'results/positive.jsonl').read_text().splitlines()]
    print(check_all(records),'polynomials verified by SymPy',sp.__version__)
