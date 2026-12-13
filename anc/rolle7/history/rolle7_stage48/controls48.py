"""Cross-check every geometric cut against archived exact polynomial witnesses."""
from pathlib import Path
from fractions import Fraction
import gzip,zipfile,io,json
from functools import lru_cache
from controls import evaluate
from regions import project
from dynamic import CLUSTERS,dictionary
def previous(archive):
 with zipfile.ZipFile(archive) as a:
    data=a.read('rolle7_stage47/stage46.zip')
    with zipfile.ZipFile(io.BytesIO(data)) as b:
        with zipfile.ZipFile(io.BytesIO(b.read('rolle7_stage46/stage45.zip'))) as c:
            allrows=[json.loads(s) for name in ['inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz'] for s in gzip.decompress(c.read('rolle7_stage45/'+name)).splitlines()]
        allrows+=list(map(json.loads,b.read('rolle7_stage46/results/positive.jsonl').splitlines()))
    allrows+=list(map(json.loads,a.read('rolle7_stage47/results/positive.jsonl').splitlines()))
 return allrows
def certify(w,cert,reg):
 intervals=[(cert['boundaries'][i],cert['boundaries'][i+1]) for i,c in enumerate(w) if c=='1']
 cuts=[]
 for flip,v in enumerate((w,w[::-1])):
    if not v.endswith('6543210'):cuts.append((flip,0,5,25,4))
    for a,s in CLUSTERS:
        if a>(6-s)//2:continue
        t,m=project(v,a,s);k=reg.get((s,a,t,m))
        if k:cuts.append((flip,a,s,k,1))
 def ok(data):
    for flip,a,s,k,q in cuts:
        pts=[(-h,-l) for l,h in data[::-1]] if flip else data
        b=a+s-1
        # The adjacent gap is strictly smaller than (k/q-1) times the cluster width.
        span=(k-q)*(pts[b][0]-pts[a][1])
        if a and q*(pts[a][1]-pts[a-1][0])<span:continue
        if b<5 and q*(pts[b+1][1]-pts[b][0])<span:continue
        return False
    return True
 if ok(intervals):return 0,len(cuts)
 den=cert['denominator']
 ints=[[Fraction(l,den),Fraction(h,den)] for l,h in intervals]
 if 'roots' in cert:
    co=[1]
    for x in cert['roots']:co=[a-x*b for a,b in zip(co+[0],[0]+co)]
 else:co=cert['coefficients']
 deriv=[(7-i)*co[i] for i in range(7)]
 def sign(x):return evaluate(deriv,x.numerator,x.denominator)
 for step in range(160):
    for pair in ints:
        a,b=pair;mid=(a+b)/2;v=sign(mid)
        if not v:pair[:]=[mid,mid]
        elif sign(a)*v<0:pair[1]=mid
        else:pair[0]=mid
    if ok(ints):return 1,len(cuts)
 raise ValueError(('actual witness conflicts with an exclusion',w,cuts))
def run(archive,db,positive=()):
 reg=dictionary(Path(db).read_text().splitlines());records=previous(archive)+list(positive)
 n=0;k=0
 for obj in records:
    refined,tests=certify(obj['word'],obj['certificate'],reg);n+=refined;k+=tests
 print('positive controls',len(records),'applicable cuts',k,'refinements',n,flush=True)
 return dict(witnesses=len(records),applicable=k,refined=n)
if __name__=='__main__':
 import sys
 args=sys.argv[1:];added=list(map(json.loads,Path(args[2]).read_text().splitlines())) if len(args)>2 else []
 run(args[0],args[1],added)
