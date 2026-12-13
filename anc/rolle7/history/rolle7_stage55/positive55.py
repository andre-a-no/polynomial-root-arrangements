from base55 import *
from concurrent.futures import ThreadPoolExecutor
from heights_exact import get_cert
from positive_checks import check_all
import subprocess,random,math
def crit(x,i):
    a,b=x[i:i+2]
    for j in range(48):
        m=(a+b)/2
        if m==a or m==b:break
        if sum(1/(m-z) for z in x)>0:a=m
        else:b=m
    return (a+b)/2
def run():
    out=W/'positive';out.mkdir(exist_ok=True);binary=out/'seek';workers=int(sys.argv[1])
    subprocess.run(['g++','-O3','-std=c++17',P/'seek55.cpp','-o',binary],check=True)
    table={w:[] for w in words()}
    for pat in ('center*.txt.gz','start*.txt.gz'):
        for f in sorted((S49/'numeric').glob(pat)):
            for row in lines(f):
                w,dist,kind,*a=row.split()
                if w not in table:continue
                dist=int(dist);x=list(map(float,a));q=x[:6] if not dist else [crit(x,j) for j in range(6)]
                if min(b-a for a,b in zip(q,q[1:]))>1e-10:table[w].append((dist,q))
    starts=[];n=int(sys.argv[2])
    for w,vals in sorted(table.items()):
        chosen=set()
        for d,q in sorted(vals):
            u=tuple(round(x,9) for x in q)
            if u in chosen:continue
            chosen.add(u);starts.append(' '.join(map(str,[w,*q])))
            if len(chosen)>=n:break
    def job(i):
        f=out/f'{i}.in';o=f.with_suffix('.hits');f.write_text('\n'.join(starts[i::workers])+'\n')
        subprocess.run([binary,f,o,sys.argv[3]],check=True);return o.read_text().splitlines()
    with ThreadPoolExecutor(workers)as pool:hits=sum(pool.map(job,range(workers)),[])
    pos={}
    for l in hits:
        w,*z=l.split();c=get_cert(w,list(map(int,z)))
        if c:pos[w]=c
    rr=[{'word':w,'certificate':c} for w,c in sorted(pos.items())];assert check_all(rr)==len(rr)
    (out/'stats.json').write_text(json.dumps({'targets':len({s.split()[0] for s in starts}),'starts':len(starts),'raw':len(hits),'witnesses':rr}))
if __name__=='__main__':run()
