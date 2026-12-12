"""Reconstruct the vertical translate from rational enclosures of the critical markers."""
from fractions import Fraction
from math import gcd
from functools import reduce
from pathlib import Path
import json
import sympy as sp
from prev_restore44 import signature
from prev_certify_new import bracket_certificate
from controls import verify
R=Path(__file__).resolve().parent
def get_cert(word,roots):
 if roots!=sorted(set(roots)) or roots[0]!=0:return
 D=roots[-1];qc=[1]
 for x in roots:qc=[a-x*b for a,b in zip(qc+[0],[0]+qc)]
 coeff=[(420//(7-j))*a for j,a in enumerate(qc)]+[0]
 t,m=signature(word)
 polynomial=sp.Poly.from_list(qc,gens=sp.Symbol('x'),domain=sp.ZZ)
 def h(x):
    v=0
    for a in coeff:v=v*x+a
    return v
 for n in [80,160,320]:
    eps=sp.Rational(D,2**n);p=polynomial;markers=[]
    for d in range(6):
        intervals=p.intervals(eps=eps)
        for ((a,b),mult) in intervals:
            if mult!=1:return
            a,b=Fraction(a),Fraction(b);markers.append((a,b,d))
        p=p.diff()
    markers.sort()
    if any(b>=a for (_,b,_),(a,_,_) in zip(markers,markers[1:])):continue
    if ''.join(str(d) for a,b,d in markers)!=t:return
    heights=[]
    for a,b,d in markers:
        v=h(a);err=(b-a)*420*D**6;heights.append((v-err,v+err))
    pos=min(lo for j,(lo,hi) in enumerate(heights) if m&(1<<j))
    neg=max(hi for j,(lo,hi) in enumerate(heights) if not m&(1<<j))
    if neg>=pos:continue
    level=(pos+neg)/2;co=[c*level.denominator for c in coeff];co[-1]-=level.numerator
    div=reduce(gcd,co);co=[c//div for c in co]
    ans=bracket_certificate(co,D,54) or bracket_certificate(co,D,140)
    if ans and ans[0]==word:verify(*ans);return ans[1]
def add():
    rows={x['word']:x['certificate'] for x in map(json.loads,(R/'results/positive.jsonl').read_text().splitlines())}
    base=set((R/'base.txt').read_text().splitlines());initial=set(rows);count=0
    for f in sorted((R/'numeric').glob('height*.hits')):
        for line in f.read_text().splitlines():
            w,*r=line.split();count+=1
            if w in rows or w not in base:continue
            c=get_cert(w,list(map(int,r)))
            if c:rows[w]=c
    (R/'results/positive.jsonl').write_text(''.join(json.dumps({'word':w,'certificate':rows[w]},separators=(',',':'))+'\n' for w in sorted(rows)))
    print('height proposals',count,'additional exact witnesses',len(set(rows)-initial),'total',len(rows),flush=True)
if __name__=='__main__':add()
