"""Controls on independently constructed rational polynomials with all 28 roots isolated."""
from base57 import *
from fractions import Fraction as F
from collections import Counter
import sympy as sp,subprocess
from tempfile import TemporaryDirectory
from math import comb,floor,ceil
from root57 import start,initial,Q,B,envelopes
from marked57 import sections
from strong57 import BOX
from support50 import full_rows
from implicit57 import render,binary
def main():
    x=sp.symbols('x');stats=Counter();tmp,exe=binary()
    from checkcone55 import basis
    for sample in range(6):
        # Perturb the polynomial with roots sqrt(3/2)*(-3,...,3), fixing its second coefficient.
        poly=sp.Poly(x**7-21*x**5+sp.Rational(11+sample,40)*x**4+(110+sp.Rational(sample,15))*x**3-sp.Rational(19+sample,30)*x**2-(121-sp.Rational(sample,12))*x+sp.Rational(9+sample,50),x)
        coeff=[F(v) for v in poly.all_coeffs()];pts=[];p=poly
        for d in range(7):
            ii=p.intervals(eps=sp.Rational(1,10**33));assert len(ii)==7-d
            pts.extend((F(a),F(b),d) for (a,b),m in ii);p=p.diff()
        pts.sort();assert all(b<c for (a,b,d),(c,e,f) in zip(pts,pts[1:]));w=''.join(str(d) for a,b,d in pts)
        for flipped in (False,True):
            ww=w[::-1] if flipped else w;zs=[(-b,-a) for a,b,d in pts[::-1]] if flipped else [(a,b) for a,b,d in pts]
            pars=[coeff[i]*((-1)**i if flipped else 1)/(comb(7,i)*B[i-3]) for i in range(3,8)]
            vals=zs+[(a,a) for a in pars];BOX[ww]=full_rows(ww);l=[floor(a*Q) for a,b in zs];h=[ceil(b*Q) for a,b in zs]
            for name,rows in [('base',start(ww)),('products',envelopes(ww,l,h)),('all_marker_signs',sections(ww,l,h))]:
                for row in rows:
                    upper=row[-1]+sum(k*(b if k>0 else a) for k,(a,b) in zip(row[:-1],vals) if k)
                    assert upper>=0,(ww,name,row)
                stats[name]+=len(rows)
            width0=zs[-1][0]-zs[0][1];width1=zs[-1][1]-zs[0][0]
            mat=[[0]*28 for _ in range(28)]
            for i,(l0,h0) in enumerate(zs):
                for j in range(i+1,28):
                    l1,h1=zs[j];mat[i][j]=ceil(65536*(h1-l0)/width0);mat[j][i]=-floor(65536*(l1-h0)/width1)
            mat[0][27]=65536;mat[27][0]=-65536
            with TemporaryDirectory()as sub:
                from pathlib import Path
                d=Path(sub);i=d/'in';o=d/'out';i.write_text(render(ww,mat));subprocess.run([exe,i,'5',o],check=True)
                assert not o.exists(),('invalid exclusion of a strictly realizable word',ww)
            stats['isolated_orientations']+=1
    print(json.dumps(stats))
if __name__=='__main__':main()
