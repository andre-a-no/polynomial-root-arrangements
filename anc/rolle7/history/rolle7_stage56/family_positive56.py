"""Look for any primitive of an open derivative family, allowing every vertical placement."""
from base56 import *
from positive55 import crit
from heights_exact import get_cert
from positive_checks import check_all
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from random import Random
import subprocess
def run():
    d=W/'familypos';d.mkdir(exist_ok=True);src=d/'search.cpp';s=(S49/'smooth49.cpp').read_text()
    old='if(positive[order[a]]==positive[order[b]])continue;';assert old in s
    s=s.replace(old,'if(order[a]>=6||order[b]>=6||positive[order[a]]==positive[order[b]])continue;')
    src.write_text(s);subprocess.run(['g++','-O3','-std=c++17',src,'-o',d/'seek'],check=True)
    table={r['tail'] for r in csv.DictReader((S55/'results/derivative_families.tsv').open(),delimiter='\t') if r['status55']=='unresolved'}
    def tail(w):return signature(w)[0]
    ws=[w for w in words() if tail(w) in table or tail(w[::-1]) in table];groups=defaultdict(list)
    for w in ws:
        for v in (w,w[::-1]):groups[tail(v)].append((w,v))
    qs=defaultdict(set)
    for f in (S49/'numeric').glob('*.txt.gz'):
        for line in lines(f):
            w,dist,kind,*z=line.split()
            if len(w)!=28 or not w.isdigit() or len(z)!=7:continue
            t=tail(w)
            if t not in table and tail(w[::-1]) not in table:continue
            x=list(map(float,z));q=x[:6] if int(dist)==0 else [crit(x,j) for j in range(6)]
            for v,rr in [(w,q),(w[::-1],[-a for a in reversed(q)])]:
                tt=tail(v)
                if tt not in table:continue
                q0=[(a-rr[0])/(rr[-1]-rr[0]) for a in rr]
                if all(b-a>1e-12 for a,b in zip(q0,q0[1:])):qs[tt].add(tuple(round(a,13) for a in q0))
    rng=Random(565912);data=[]
    for t in sorted(table):
        vals=sorted(qs[t]);rng.shuffle(vals);ref=groups[t][0][1]
        if not vals:vals=[tuple(j/5 for j in range(6))]
        for i in range(260):
            rr=vals[i%len(vals)];amp=(0,.03,.12,.4,1,1.8)[i%6];ds=[(b-a)*math.exp(amp*rng.gauss(0,1)) for a,b in zip(rr,rr[1:])]
            x=[0]
            for a in ds:x.append(x[-1]+a/sum(ds))
            data.append(' '.join(map(str,[ref,0,'root',*x,1])))
    rng.shuffle(data)
    def job(j):
        f=d/f'{j}.in';f.write_text('\n'.join(data[j::3])+'\n');o=f.with_suffix('.out');subprocess.run([d/'seek',f,o],check=True);return o.read_text().splitlines()
    with ThreadPoolExecutor(3)as pool:hits=sum(pool.map(job,range(3)),[])
    pos={};seen=set()
    for l in hits:
        ref,*r=l.split();q=tuple(map(int,r));key=tail(ref),q
        if key in seen:continue
        seen.add(key)
        for w,v in groups[tail(ref)]:
            if w in pos:continue
            rr=list(q) if w==v else [q[-1]-x for x in reversed(q)];cert=get_cert(w,rr)
            if cert:pos[w]=cert
    out=[{'word':w,'certificate':c} for w,c in sorted(pos.items())];assert check_all(out)==len(out)
    (d/'results.json').write_text(json.dumps({'families':len(table),'targets':len(ws),'starts':len(data),'raw':len(hits),'witnesses':out}))
if __name__=='__main__':run()
