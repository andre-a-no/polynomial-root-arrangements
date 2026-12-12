"""Start each target near known integer-polynomial witnesses for adjacent words."""
import gzip,hashlib,json,zipfile
from pathlib import Path
R=Path(__file__).resolve().parent
def swapped(w):
    for i in range(len(w)-1):
        if abs(int(w[i])-int(w[i+1]))>=2:
            yield w[:i]+w[i+1]+w[i]+w[i+2:]
def root_coordinates(w,cert):
    if 'roots' in cert:roots=cert['roots']
    else:
        c=cert['coefficients'];q=cert['denominator']*(1<<46)
        coeff=[a*q**i for i,a in enumerate(c)]
        def sign(t):
            v=0
            for a in coeff:v=v*t+a
            return v
        roots=[]
        for i,k in enumerate(w):
            if k!='0':continue
            a,b=[t<<46 for t in cert['boundaries'][i:i+2]];sa=sign(a)
            for _ in range(72):
                m=(a+b)//2
                if m<=a:break
                sm=sign(m)
                if sm==0:a=b=m;break
                if (sm<0)==(sa<0):a=m
                else:b=m
            roots.append((a+b)//2)
    return [(v-roots[0])/(roots[-1]-roots[0]) for v in roots]
def main():
    known={}
    if not (R/'prev_witnesses.jsonl.gz').exists():
        with zipfile.ZipFile(R/'stage45.zip') as archive:
            for fn,local in [('inputs/witnesses.jsonl.gz','prev_witnesses.jsonl.gz'),('results/new_witnesses.jsonl.gz','prev_new_witnesses.jsonl.gz'),('results/unresolved_canonical.txt.gz','baseline.txt')]:
                blob=archive.read('rolle7_stage45/'+fn)
                (R/local).write_bytes(gzip.decompress(blob) if local=='baseline.txt' else blob)
    for p in (R/'prev_witnesses.jsonl.gz',R/'prev_new_witnesses.jsonl.gz'):
        with gzip.open(p,'rt') as f:
            for x in map(json.loads,f):known[x['word']]=x['certificate']
    targets=(R/'baseline.txt').read_text().splitlines();rows=[];cache={}
    for w in targets:
        near=set(swapped(w))
        options=[(1,z) for z in near if min(z,z[::-1]) in known]
        if len(options)<3:
            second=set(v for u in near for v in swapped(u) if v!=w and v not in near)
            options.extend((2,z) for z in second if min(z,z[::-1]) in known)
        options.sort(key=lambda t:(t[0],hashlib.sha256((w+t[1]).encode()).digest()))
        for d,z in options[:4]:
            can=min(z,z[::-1])
            if can not in cache:cache[can]=root_coordinates(can,known[can])
            x=cache[can]
            if z!=can:x=[1-v for v in x[::-1]]
            if min(b-a for a,b in zip(x,x[1:]))<1e-14:continue
            rows.append((w,d,z,*x))
    rows.sort(key=lambda t:(t[1],hashlib.sha256((t[0]+t[2]).encode()).digest()))
    (R/'numeric/neighbors.txt').write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
    print(len(rows),len({r[0] for r in rows}),'targets',sum(r[1]==1 for r in rows),'adjacent seeds')
if __name__=='__main__':main()
