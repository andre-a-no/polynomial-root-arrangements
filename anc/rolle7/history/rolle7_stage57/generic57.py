"""Exact genericity witnesses. Each determinant is a univariate polynomial in the perturbation."""
import sympy as sp
from math import prod
x,t=sp.symbols('x t')
roots=[0,3,8,19,37,62,107]
P=prod(x-i for i in roots)
def check():
    details={}
    def coprime(polys):
        acc=sp.Poly(1,t,domain='QQ')
        degrees=[]
        for tag,z in polys:
            g=sp.Poly(z,t,domain='QQ').monic();assert not g.is_zero,tag
            assert g.gcd(g.diff()).degree()==0 and g.gcd(acc).degree()==0,tag
            degrees.append(g.degree());acc*=g
        return degrees
    a=13
    for k in range(1,8):
        h=[sp.diff(P+t*(x-a)**k,x,d) for d in range(7)]
        assert all(h[d].subs(x,a)!=0 for d in range(k))
        polys=[('edge',sp.resultant(h[0],h[1],x)),('piv',h[k].subs(x,a) if k<7 else 1)]
        polys.extend(((d,e),sp.resultant(h[d],h[e],x)) for d in range(k+1) for e in range(d+2,7))
        if k==7:polys=[(tag,sp.cancel(v/(t+1)) if tag!='piv' else v) for tag,v in polys]
        degrees=coprime(polys)
        expected=[7-int(k==7),int(k<7)]+[7-(d if e<=k else e)-int(k==7) for d in range(k+1) for e in range(d+2,7)]
        assert degrees==expected,(k,degrees,expected)
        details[str(k)]=degrees
    b=41
    for p,q in ((1,1),(1,2),(2,1),(2,2),(1,3),(3,1),(2,3),(3,2),(3,3),(1,6),(6,1),(2,5),(5,2),(3,4),(4,3),(1,4),(4,1),(1,5),(5,1),(2,4),(4,2)):
        k=p+q
        r=[sp.diff((x-a)**p*(x-b)**q,x,d) for d in range(7)]
        h=[sp.diff(P,x,d)+t*r[d] for d in range(7)]
        pairs=[(0,1)]+[(d,e) for d in range(k+1) for e in range(d+2,7)]
        polys=[((d,e),sp.resultant(h[d],h[e],x)) for d,e in pairs]
        degrees=[int(7-d+k-e-sp.degree(sp.gcd(r[d],r[e]),x)) if e<=k else 7-e for d,e in pairs]
        if k==7:
            polys=[(tag,sp.cancel(v/(t+1))) for tag,v in polys];degrees=[j-1 for j in degrees]
        for c in (a,b):
            for d in range(7):
                if r[d].subs(x,c)!=0:
                    polys.append(((c,d),h[d].subs(x,c)));degrees.append(1)
                else:assert h[d].subs(x,c)!=0
        assert degrees==coprime(polys),(p,q)
        details[f'T{p}{q}']=degrees
    for m in (4,5,6):
        k=7-m
        ht=[sp.diff(P+t*sp.diff(P,x,m),x,d) for d in range(7)]
        pairs=[(0,1)]+[(d,e) for d in range(k+1) for e in range(d+2,7)]
        # For two varying layers the elimination in x has degree at most
        # (7-d)+(k-e); one fixed layer contributes at most 7-e.
        polys=[((d,e),sp.resultant(ht[d],ht[e],x)) for d,e in pairs]
        degrees=coprime(polys)
        expected=[0 if e-d==m else (7-d+k-e if e<=k else 7-e) for d,e in pairs]
        assert degrees==expected,(m,degrees,expected)
        details['D'+str(m)]=degrees
    for r in roots:
        Q=sp.div(P,x-r)[0];polys=[('pivot',Q.subs(x,r)+t)]
        for d in range(2,7):
            polys+=[(('orig1',d),sp.resultant(sp.diff(P,x,d),sp.diff(P,x)+t,x)),(('orig0',d),sp.resultant(sp.diff(P,x,d),Q+t,x))]
        polys+=[(('quot',d),sp.resultant(sp.diff(Q,x,d),Q+t,x)) for d in range(1,6)]
        details['r'+str(r)]=coprime(polys)
    return details
if __name__=='__main__':print(check())
