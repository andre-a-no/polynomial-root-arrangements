"""Rational septics and Sturm isolation used as positive controls for the new inequalities."""
from base61 import *
from polar61 import controls, necessary, SCALE
from root57 import B
from fractions import Fraction as F
from math import floor,ceil,comb,factorial
from box61 import XQ,CQ,binary
import random,sympy as sp,subprocess

def checks(limit=28):
    row_count=0;vieta_count=0;slot_count=0;mean_count=0;area_count=0;bernstein_count=0;box_count=0
    X=sp.symbols('x');rng=random.Random(610714);base=[-4,-2,-1,0,1,2,4];seen=set();count=0;rows=0
    while count<limit:
        vals=[rng.randrange(-7,8) for _ in range(6)];vals.append(-sum(vals));norm=sum(e*e for e in vals)
        if not norm:continue
        proj=2*F(sum(x*y for x,y in zip(base,vals)),norm)
        xs=[x-proj*y for x,y in zip(base,vals)]
        if len(set(xs))<7 or sum(xs) or sum(a*a for a in xs)!=42:continue
        p=sp.Poly.from_list([1],X,domain=sp.QQ)
        for t in xs:p*=sp.Poly(X-sp.Rational(t.numerator,t.denominator),X)
        co=list(map(F,p.all_coeffs()));pts=[];f=p
        for d in range(7):
            pts.extend((F(a),F(b),d) for (a,b),m in f.intervals(eps=sp.Rational(1,10**18)))
            f=f.diff()
        pts.sort()
        if len(pts)!=28 or any(b>=c for (a,b,d),(c,e,f) in zip(pts,pts[1:])):continue
        word=''.join(str(d) for a,b,d in pts)
        if word in seen or word[::-1] in seen:continue
        seen.add(word);count+=1
        for side in (False,True):
            ww=word[::-1] if side else word
            zz=[(-b,-a) for a,b,d in pts[::-1]] if side else [(a,b) for a,b,d in pts]
            parms=[co[j]*(-1 if side and j%2 else 1)/(comb(7,j)*B[j-3]) for j in range(3,8)]
            vals=zz+[(v,v) for v in parms]
            for q in (512,1024):
                for radius in (0,23):
                    l=[floor(a*q)-radius for a,b in vals];h=[ceil(b*q)+radius for a,b in vals]
                    for r in necessary(ww,l,h,q):
                        upper=r[-1]+sum(k*(b if k>0 else a) for k,(a,b) in zip(r,vals) if k)
                        assert upper>=0,(ww,r)
                        row_count+=1
                    from vieta61 import constraints as vieta
                    from grid60 import grid
                    with grid(q):vrows=vieta(ww,l,h,q)
                    for r in vrows:
                        upper=r[-1]+sum(k*(b if k>0 else a) for k,(a,b) in zip(r,vals) if k)
                        assert upper>=0,(ww,r)
                        vieta_count+=1
                    from slots61 import constraints as slots
                    with grid(q):trows=slots(ww,l,h,q)
                    for r in trows:
                        bound=r[-1]+sum(k*(b if k>0 else a) for k,(a,b) in zip(r,vals) if k)
                        assert bound>=0,(ww,r)
                        slot_count+=1
                    from mean61 import constraints as means
                    with grid(q):arows=means(ww,l,h,q)
                    for r in arows:
                        bound=r[-1]+sum(k*(b if k>0 else a) for k,(a,b) in zip(r,vals) if k)
                        assert bound>=0,(ww,r)
                        mean_count+=1
                    from area61 import constraints as area
                    for r in area(ww,l,h,q):
                        bound=r[-1]+sum(k*(b if k>0 else a) for k,(a,b) in zip(r,vals) if k)
                        assert bound>=0,(ww,r)
                        area_count+=1
                # Check degree elevation directly against the monic derivative of the original polynomial.
                for i in (0,7,16,27):
                    lo,hi=l[i],h[i];x=F(lo+2*hi,3*q)
                    for n in range(1,8):
                        coeff=controls(q,lo,hi,n)
                        expected=sum(v*F(comb(n,j),comb(7,j))*x**(n-j)*(-1 if side and j%2 else 1) for j,v in enumerate(co[:n+1]))
                        blend=sum(comb(7,k)*2**k*(row[-1]+sum(a*b for a,b in zip(row,parms))) for k,row in enumerate(coeff))
                        assert blend==expected*SCALE*q**7*3**7
                        bernstein_count+=1
            for radius in (0,23):
                scales=[XQ]*28+[CQ]*5
                bounds=[(max(-6*s if i<28 else -s,floor(a*s)-radius),min(6*s if i<28 else s,ceil(b*s)+radius)) for i,((a,b),s) in enumerate(zip(vals,scales))]
                with tempfile.TemporaryDirectory() as d:
                    f=Path(d)/'data';f.write_text(ww+'\n'+''.join(f'{a} {b}\n' for a,b in bounds)+'0\n')
                    out=subprocess.check_output([binary()[1],f,'probe'],text=True).splitlines()
                assert len(out)==33
                for string,(a,b),s in zip(out,vals,scales):
                    lo,hi=map(int,string.split());assert lo<=a*s<=b*s<=hi
                box_count+=1
    return dict(rational_polynomials=count,oriented_words=2*count,grid_denominators=[512,1024],interval_radii=[0,23],rows_checked=row_count,vieta_rows_checked=vieta_count,rank_rows_checked=slot_count,group_mean_rows_checked=mean_count,area_rows_checked=area_count,bernstein_identities=bernstein_count,contracted_boxes_checked=box_count,false_exclusions=0)

if __name__=='__main__':print(json.dumps(checks()),flush=True)
