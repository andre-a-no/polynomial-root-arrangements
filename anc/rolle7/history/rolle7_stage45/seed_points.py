"""Extract normalized critical-point seeds from exact known realizations."""
import gzip,json
from pathlib import Path
from controls import verify
from restore44 import signature
ROOT=Path(__file__).resolve().parent
SCALE=1<<42
def coefficients(c):
    if 'coefficients' in c:return c['coefficients']
    p=[1]
    for x in c['roots']:p=[a-x*b for a,b in zip(p+[0],[0]+p)]
    return p
def prepare():
    rows=set()
    with gzip.open(ROOT/'inputs/witnesses.jsonl.gz','rt') as f:
        for line in f:
            rec=json.loads(line);word=rec['word']; cert=rec['certificate']
            q=cert['denominator']*(1<<18);p=coefficients(cert);v=cert['boundaries']
            cp=[p[i]*(7-i)*q**i for i in range(7)]
            def value(t):
                z=cp[0]
                for h in cp[1:]:z=z*t+h
                return z
            roots=[]
            for k,letter in enumerate(word):
                if letter!='1':continue
                a,b=v[k]<<18,v[k+1]<<18;neg=value(a)<0
                for _ in range(43):
                    m=(a+b)//2
                    if m<=a:break
                    vm=value(m)
                    if vm==0:a=b=m;break
                    if (vm<0)==neg:a=m
                    else:b=m
                roots.append((a+b)//2)
            center=tuple(round((x-roots[0])*SCALE/(roots[-1]-roots[0])) for x in roots[1:5])
            if not (0<center[0]<center[1]<center[2]<center[3]<SCALE):continue
            reflected=tuple(SCALE-x for x in reversed(center));rows.add(min(center,reflected))
    (ROOT/'output/seeds.txt').write_text(''.join(' '.join(map(str,row))+'\n' for row in sorted(rows)))
    print('Unique numerical seeds:',len(rows),flush=True)
if __name__=='__main__':prepare()
