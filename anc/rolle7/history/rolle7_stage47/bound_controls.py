"""Check the marker inequalities on each old and new exact realization."""
import gzip, io, json, zipfile
from functools import lru_cache
from pathlib import Path
from controls import evaluate
from fractions import Fraction

@lru_cache(maxsize=None)
def required(word_tail):
    positions=[[i for i,c in enumerate(word_tail) if c==str(d)] for d in range(6)]
    assert [len(row) for row in positions]==list(range(6,0,-1))
    out=[0]*6
    for d,layer in enumerate(positions):
        for e,others in enumerate(positions):
            for j,pos in enumerate(others[:-1]):
                if pos>layer[-1]:
                    for index in range(j+e,5):out[index]=max(out[index],6-d)
    return out

def tests(poly,reverse,force=False):
    word=poly['word'];cert=poly['certificate'];b=cert['boundaries']
    critical=[(b[i],b[i+1]) for i,c in enumerate(word) if c=='1']
    def reflection(intervals):return [(-right,-left) for left,right in reversed(intervals)]
    tail=''.join(str(int(c)-1) for c in word if c!='0')
    bounds=required(tail[::-1] if reverse else tail)
    def certified(data):
        arr=reflection(data) if reverse else data
        return all(not k or 6*arr[j][0]>=(6-k)*arr[0][1]+k*arr[5][1] for j,k in enumerate(bounds))
    if certified(critical):return 0
    q=cert['denominator']
    if 'roots' in cert:
        c=[1]
        for x in cert['roots']:c=[a-x*b for a,b in zip(c+[0],[0]+c)]
    else:c=cert['coefficients']
    derivative=[(7-i)*c[i] for i in range(7)]
    intervals=[[Fraction(a,q),Fraction(b,q)] for a,b in critical]
    def s(x):return evaluate(derivative,x.numerator,x.denominator)
    for step in range(160):
        if certified(intervals):return 1
        for pair in intervals:
            a,b=pair;mid=(a+b)/2;v=s(mid)
            if not v:pair[:]=[mid,mid]
            elif s(a)*v<0:pair[1]=mid
            else:pair[0]=mid
    raise AssertionError((word,reverse,bounds))

def check(previous,witness):
    with zipfile.ZipFile(previous) as z:
        with zipfile.ZipFile(io.BytesIO(z.read('rolle7_stage46/stage45.zip'))) as older:
            data=[json.loads(line) for name in ['inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz'] for line in gzip.decompress(older.read('rolle7_stage45/'+name)).splitlines()]
        data.extend(map(json.loads,z.read('rolle7_stage46/results/positive.jsonl').splitlines()))
    data.extend(map(json.loads,witness.read_text().splitlines()))
    extra=sum(tests(row,o) for row in data for o in (False,True))
    print(len(data),'canonical witnesses verified in both orientations;',extra,'orientations needed additional isolation')
if __name__=='__main__':
    import sys
    check(Path(sys.argv[1]),Path(sys.argv[2]))
