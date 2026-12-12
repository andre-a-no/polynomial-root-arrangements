"""Check configurations of all known polynomials against the local band ledger."""
import json,sys
from fractions import Fraction
from pathlib import Path
from controls48 import previous
from controls import evaluate
from regions import independent_projection
from strip_cover import strips
def run(archive,dbfile,positives):
    db=strips(Path(dbfile).read_text().splitlines());rows=previous(archive)+list(positives);count=0;refined=0
    for row in rows:
        w=row['word'];cert=row['certificate'];constraints=[]
        for flip,v in enumerate((w,w[::-1])):
            for band in db.get(independent_projection(v,0,5),[]):constraints.append((flip,band))
        if not constraints:continue
        count+=len(constraints)
        critical=[(cert['boundaries'][i],cert['boundaries'][i+1]) for i,c in enumerate(w) if c=='1']
        def ok(pts):
            for flip,j in constraints:
                x=[(-b,-a) for a,b in reversed(pts)] if flip else pts
                if 8*(x[4][1]-x[0][0])<j*(x[5][0]-x[0][1]):continue
                if 8*(x[4][0]-x[0][1])>(j+1)*(x[5][1]-x[0][0]):continue
                return False
            return True
        if ok(critical):continue
        refined+=1;q=cert['denominator']
        ints=[[Fraction(a,q),Fraction(b,q)] for a,b in critical]
        if 'roots' in cert:
            co=[1]
            for r in cert['roots']:co=[a-r*b for a,b in zip(co+[0],[0]+co)]
        else:co=cert['coefficients']
        derivative=[(7-i)*co[i] for i in range(7)]
        def sign(x):return evaluate(derivative,x.numerator,x.denominator)
        for step in range(180):
            for pair in ints:
                a,b=pair;mid=(a+b)/2;v=sign(mid)
                if not v:pair[:]=[mid,mid]
                elif sign(a)*v<0:pair[1]=mid
                else:pair[0]=mid
            if ok(ints):break
        else:raise ValueError(('witness in a certified empty strip',w))
    print(len(rows),'witnesses',count,'applicable strip exclusions',refined,'needed refined intervals',flush=True)
if __name__=='__main__':
    run(sys.argv[1],sys.argv[2],map(json.loads,Path(sys.argv[3]).read_text().splitlines()))
