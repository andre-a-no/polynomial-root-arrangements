"""One strict integer-coefficient example close to the optimal five-point cutoff."""
import json
from fractions import Fraction
from pathlib import Path
import sympy as sp
from prev_certify_new import bracket_certificate
def make():
    m=10**8;t=Fraction(6239,1000);a,b=t.numerator,t.denominator
    co=[30*b,-35*(a+b)*m,42*a*m*m]
    for root in (0,1,3,7,12):co=[c-root*d for c,d in zip(co+[0],[0]+co)]
    p=sp.Poly.from_list(co,gens=sp.Symbol('x'),domain=sp.ZZ);q=p.diff()
    roots=[tuple(map(Fraction,i)) for i,n in q.intervals(eps=sp.Rational(1,2**30)) if n==1];assert len(roots)==6
    l=(roots[4][0]-roots[0][1])/(roots[5][1]-roots[0][0]);u=(roots[4][1]-roots[0][0])/(roots[5][0]-roots[0][1])
    assert Fraction(16027,100000)<l<u<Fraction(16029,100000)
    critical=p
    allroots=[]
    for d in range(7):
        intervals=critical.intervals(eps=sp.Rational(1,2**30));assert len(intervals)==7-d
        allroots.extend((Fraction(s),Fraction(t),d) for (s,t),n in intervals if n==1)
        critical=critical.diff()
    allroots.sort();assert len(allroots)==28 and all(x[1]<y[0] for x,y in zip(allroots,allroots[1:]))
    word=''.join(str(d) for s,t,d in allroots);assert not word.endswith('6543210')
    v=bracket_certificate(co,6*m,60);assert v and v[0]==min(word,word[::-1])
    return {'original_word':word,'original_coefficients':co,'width_lower':str(l),'width_upper':str(u),'word':v[0],'certificate':v[1]}
if __name__=='__main__':
    data=make()
    print(data['original_word'],float(Fraction(data['width_lower'])),float(Fraction(data['width_upper'])),flush=True)
    (Path(__file__).resolve().parent/'results/sharp_example.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
