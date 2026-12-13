"""Exhaustive derivative-tail lifting; no floating point arithmetic."""
import gzip
import json
from fractions import Fraction
from itertools import product
from math import factorial, prod
from pathlib import Path
from .words import count_words, enumerate_words, kostov_shapiro_admissible
from .witnesses import verify_collection

ROOT = Path(__file__).resolve().parents[1]

def lifts(tail):
    shifted = ''.join(str(int(c)+1) for c in tail)
    pos = [i for i,c in enumerate(tail) if c == '0']
    slots = [range(a+1,b+1) for a,b in zip(pos,pos[1:])]
    for chosen in product(*slots):
        cuts = (0,)+chosen+(len(tail),)
        yield '0'+'0'.join(shifted[a:b] for a,b in zip(cuts,cuts[1:]))+'0'

def shifted_tableau_count(n):
    lam = list(range(n,0,-1))
    ans = Fraction(factorial(n*(n+1)//2),prod(factorial(x) for x in lam))
    for i,a in enumerate(lam):
        for b in lam[i+1:]: ans *= Fraction(a-b,a+b)
    if ans.denominator != 1: raise ValueError('Nonintegral count')
    return ans.numerator

def main():
    out = ROOT/'results'; out.mkdir(exist_ok=True)
    for n in range(2,7):
        generated = {w for t in enumerate_words(n-1) for w in lifts(t)}
        if generated != set(enumerate_words(n)): raise ValueError('Lifting mismatch')
    for n in range(1,9):
        if count_words(n) != shifted_tableau_count(n): raise ValueError('Count mismatch')
    tails = verify_collection(ROOT/'data/certificates_n6.json',6)
    if len(tails)!=2706 or {w[::-1] for w in tails}!=tails: raise ValueError('Tail corpus')
    if not all(kostov_shapiro_admissible(w,6) for w in tails): raise ValueError('Tail KS')
    counts={'formal':count_words(7),'derivative_tail':0,'kostov_shapiro':0,'canonical_candidates':0}
    by_tail={}
    with gzip.open(out/'candidates_canonical.txt.gz','wt') as f:
        for tail in sorted(tails):
            total=kept=0
            for w in lifts(tail):
                total+=1
                if not kostov_shapiro_admissible(w,7): continue
                kept+=1
                if w < w[::-1]:
                    f.write(w+'\n'); counts['canonical_candidates']+=1
            by_tail[tail]={'lifts':total,'after_ks':kept}
            counts['derivative_tail']+=total
            counts['kostov_shapiro']+=kept
    if counts['kostov_shapiro'] != 2*counts['canonical_candidates']: raise ValueError('Symmetry')
    (out/'enumeration.json').write_text(json.dumps(counts,indent=2)+'\n')
    (out/'counts_by_tail.json').write_text(json.dumps(by_tail,indent=2)+'\n')
    print(json.dumps(counts),flush=True)

if __name__=='__main__': main()
