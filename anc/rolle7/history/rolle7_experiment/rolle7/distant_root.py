"""Exact construction of w(Q)6543210 by appending a sufficiently distant root.

All proposals and acceptances use integer/rational arithmetic, with no root
finder. For j<=5, ( (x-R)Q )^(j)=(x-R)Q^(j)+jQ^(j-1).
"""
import gzip,json
from fractions import Fraction
from pathlib import Path
from .witnesses import read_json,from_integer_roots,differentiate,scaled_value,verify_witness,VerificationError
from .audit import reflect

ROOT=Path(__file__).resolve().parents[1]

def lift(word,record):
    coeff=from_integer_roots(record['roots']) if 'roots' in record else record['coefficients']
    derivatives=[coeff]
    for j in range(1,6):derivatives.append(differentiate(derivatives[-1]))
    q=record['denominator'];bounds=record['boundaries'];lower=Fraction(16*(max(abs(x) for x in bounds)//q+1))
    for i,label in enumerate(word):
        j=int(label)
        for b in (bounds[i],bounds[i+1]):
            threshold=Fraction(b,q)
            if j:
                cur=scaled_value(derivatives[j],b,q)
                prev=scaled_value(derivatives[j-1],b,q)
                threshold+=Fraction(j*prev,q*cur)
            lower=max(lower,threshold)
    R=lower.numerator//lower.denominator+2
    target=word+'6543210'
    for _ in range(100):
        p=[coeff[0]]+[coeff[i]-R*coeff[i-1] for i in range(1,len(coeff))]+[-R*coeff[-1]]
        endpoints=bounds+[k*R*q//14 for k in (3,5,7,9,11,13)]+[(R+1)*q]
        cert={'coefficients':p,'denominator':q,'boundaries':endpoints}
        try:verify_witness(target,cert,7)
        except (VerificationError,ValueError):R*=2;continue
        if target>target[::-1]:target=target[::-1];cert=reflect(cert)
        verify_witness(target,cert,7);verify_witness(target[::-1],reflect(cert),7)
        return target,cert,R
    raise RuntimeError('Distant-root construction did not finish; no exclusion inferred')

def main():
    data=read_json(ROOT/'data/certificates_n6.json');seen=set();largest=0
    with gzip.open(ROOT/'results/witnesses_distant_root.jsonl.gz','wt',compresslevel=9) as f:
        for word,record in data.items():
            w,cert,R=lift(word,record)
            if w in seen:raise ValueError('Unexpected duplicate')
            seen.add(w);largest=max(largest,R)
            f.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
    print('Exact distant-root pairs:',len(seen),'largest R:',largest,flush=True)

if __name__=='__main__':main()
