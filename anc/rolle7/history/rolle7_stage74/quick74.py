"""Replay the portable geometric certificates using only the Python standard library."""
from functools import lru_cache
import hashlib
import json
from pathlib import Path
from cells73 import signature

def verify_case(method,w,indices,proof):
    if method=='four':
        from four74 import check
    elif method=='refined':
        from refine74 import check
    elif method=='mixed':
        from mixed74 import check
    elif method=='circuit':
        from circuit74 import check
    elif method=='sub':
        from subdivide74 import check
    elif method=='bern':
        from bern74 import check
    else:raise ValueError(method)
    return check(w,[indices,proof])

def replay(records):
    templates=records['templates'];cases=records['cases']
    used=set();counts={};steps=0
    for w,(key,flip,idx) in cases.items():
        assert len(w)==28 and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1)) and w<w[::-1]
        assert type(flip) is bool and type(key) is int and 0<=key<len(templates)
        v=w[::-1] if flip else w
        method,signs,proof=templates[key]
        assert signs==[list(signature(v,i)) for i in idx]
        steps+=verify_case(method,v,idx,proof)
        used.add(key);counts[method]=counts.get(method,0)+1
    assert used==set(range(len(templates)))
    return counts,steps

def identities(methods):
    from math import comb
    from fractions import Fraction
    import random
    from cone73 import determinant
    rng=random.Random(74074);checks=0
    # Degree-elevated tensor identity at interior and boundary points, on all monomials.
    from cells73 import bernstein_row
    for m,n in [(0,0),(0,15),(7,8),(15,15)]:
        for i in range(8):
            for d,e in [(0,3),(1,5),(2,0),(6,4)]:
                for u,v in [(0,0),(1,3),(4,2),(4,4)]:
                    val=0
                    for a in range(8):
                        for b in range(8):
                            coeff=bernstein_row(d,m,a,16)[i]-3*bernstein_row(e,n,b,16)[i]
                            val+=coeff*comb(7,a)*u**a*(4-u)**(7-a)*comb(7,b)*v**b*(4-v)**(7-b)
                    t=Fraction(4*m+u,64);s=Fraction(4*n+v,64)
                    target=(comb(i,d)*t**(i-d) if i>=d else 0)-3*(comb(i,e)*s**(i-e) if i>=e else 0)
                    assert val==105*16**7*4**14*target
                    checks+=1
    if 'circuit' in methods or 'sub' in methods:
        from circuit74 import coefficients
        for _ in range(64):
            rows=tuple(sorted(rng.sample([(t,d) for t in range(4) for d in range(8)],8)))
            for gaps in [(1,2,3),(3,1,4),(2,5,1)]:
                a,b,c=gaps;ts=(0,a,a+b,a+b+c)
                matrix=[[comb(k,d)*ts[t]**(k-d) if k>=d else 0 for k in range(8)] for t,d in rows]
                assert determinant(matrix)==sum(v*a**e[0]*b**e[1]*c**e[2] for e,v in coefficients(rows))
                checks+=1
    return checks
def coefficient_audit(templates):
    from math import comb
    from cells73 import conformal,controls
    rays=set()
    for _,sig,_ in templates:rays.update(conformal(tuple(sig[0]),tuple(sig[-1])))
    def halve(z):
        left=[];right=[]
        for i in range(8):
            left.append(z[0]*(1<<(7-i)));right.append(z[-1]*(1<<(7-i)))
            z=[a+b for a,b in zip(z,z[1:])]
        return left,right[::-1]
    count=0
    for p in sorted(rays):
        for d in range(8):
            root=[sum(p[v+d]*comb(v+d,d)*comb(h,v)*(105//comb(7,v)) for v in range(min(h,7-d)+1)) for h in range(8)]
            cells=[root]
            for _ in range(4):cells=[q for cell in cells for q in halve(cell)]
            for m,coefs in enumerate(cells):
                assert tuple(coefs)==controls(p,d,m,16)
                count+=len(coefs)
    return count

def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    data=json.loads((Path(__file__).parent/'results/geometric.json').read_text())
    c,n=replay(data)
    print(f'{sum(c.values())} mirror pairs, {len(data["templates"])} templates, {n} certificate checks, {identities(c)} identity checks, {coefficient_audit(data["templates"])} independent Bernstein coefficient checks')
if __name__=='__main__':main()
