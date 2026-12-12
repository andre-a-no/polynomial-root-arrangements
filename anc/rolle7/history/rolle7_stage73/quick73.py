"""Verify just the three-point certificates, using only the Python standard library."""
from fractions import Fraction
from math import comb
from pathlib import Path
import json
from cells73 import check,controls

def basis_controls():
    # Test the basis transform via evaluations, independent of coefficient construction.
    count=0;n=16
    for k in range(8):
        poly=tuple(int(i==k) for i in range(8))
        for d in range(8):
            for m in range(16):
                coeff=controls(poly,d,m,n)
                # Eight distinct points determine a polynomial of degree at most seven.
                for j in range(8):
                    left=sum(v*comb(7,h)*j**h*(7-j)**(7-h) for h,v in enumerate(coeff))
                    t=Fraction(7*m+j,7*n)
                    right=105*n**7*7**7*(comb(k,d)*t**(k-d) if k>=d else 0)
                    assert left==right
                    count+=1
    return count

def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    root=Path(__file__).resolve().parent
    records=json.loads((root/'results/three_point.json').read_text())
    assert all(len(w)==28 and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1)) and w<w[::-1] for w in records)
    n=basis_controls()
    total=sum(check(w,rec) for w,rec in records.items())
    print(f'{len(records)} mirror pairs, {total} cell checks, {n} basis identity checks')
if __name__=='__main__':main()
