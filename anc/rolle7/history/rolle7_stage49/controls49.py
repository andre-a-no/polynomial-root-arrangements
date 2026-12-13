"""Generate exact real-rooted controls, then check every necessary row at each one."""
from pathlib import Path
import math,random,json
from concurrent.futures import ProcessPoolExecutor
from itertools import accumulate
import numpy as np
import sympy as sp
from verify_lp49 import matrices
def one(points):
    x=sp.symbols('x');p=sp.Poly.from_list([1],x)
    for r in points:p*=sp.Poly(x-r,x)
    markers=[]
    for d in range(7):
        for (a,b),m in p.intervals(eps=sp.Rational(1,2**43)):
            assert m==1
            markers.append((sp.Rational(a),sp.Rational(b),d))
        p=p.diff()
    markers.sort()
    if any(b>=c for (a,b,d),(c,e,f) in zip(markers,markers[1:])):return (0,0)
    w=''.join(str(d) for a,b,d in markers);A,E=matrices(w)
    # Enclose positions on an integer grid; all interval checks below use Python integers.
    scale=2**44
    gl=np.array([int(sp.floor(c*scale))-int(sp.ceiling(b*scale)) for (a,b,d),(c,e,f) in zip(markers,markers[1:])],dtype=object)
    gh=np.array([int(sp.ceiling(e*scale))-int(sp.floor(a*scale)) for (a,b,d),(c,e,f) in zip(markers,markers[1:])],dtype=object)
    def maximum(M):return M.clip(0)@gh+M.clip(max=0)@gl
    assert min(maximum(A))>=0 and min(maximum(E))>=0 and min(maximum(-E))>=0
    q=[(a,b) for a,b,d in markers if d==1]
    assert 5*(points[-1]-points[0])<=6*(q[-1][1]-q[0][0])
    return (1,len(A)+len(E))
if __name__=='__main__':
    rng=random.Random(49777);points=[sorted(rng.sample(range(361),7)) for j in range(120)]
    with ProcessPoolExecutor(3) as pool:r=list(pool.map(one,points))
    print(sum(a for a,b in r),sum(b for a,b in r),'exact control polynomials and compatible row enclosures')
