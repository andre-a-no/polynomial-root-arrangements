"""Use models of the seven-marker projection as new starts for the complete constraints."""
from base55 import *
from random import Random
from heights_exact import get_cert
from positive_checks import check_all
from concurrent.futures import ThreadPoolExecutor
import re,math,subprocess
def run():
    d=W/'satstarts';d.mkdir(exist_ok=True);rng=Random(550020);data=[];n=0;ws=set()
    for line in (W/'projection/answers.jsonl').read_text().splitlines():
        _,answer,model,group=json.loads(line)
        if answer!='sat':continue
        r=[0]+[float(v) for v in re.findall(r'\([abcd] ([0-9.]+)\??\)',model)]+[1];assert len(r)==6
        g=[b-a for a,b in zip(r,r[1:])];assert min(g)>0;n+=1
        for w in group:
            ws.add(w)
            for i in range(32):
                amp=(0,.03,.12,.4,.7,1.,1.4,2.)[i%8];q=[v*math.exp(amp*rng.gauss(0,1)) for v in g];z=[0]
                for v in q:z.append(z[-1]+v/sum(q))
                data.append(' '.join(map(str,[w,0,'sat',*z,0])))
    exe=d/'search';subprocess.run(['g++','-O3','-std=c++17',S49/'smooth49.cpp','-o',exe],check=True)
    def job(j):
        src=d/f'{j}.in';out=d/f'{j}.out';src.write_text('\n'.join(data[j::4])+'\n');subprocess.run([exe,src,out],check=True);return out.read_text().splitlines()
    with ThreadPoolExecutor(4)as pool:hits=sum(pool.map(job,range(4)),[])
    pos={}
    for l in hits:
        w,*z=l.split();c=get_cert(w,list(map(int,z)))
        if c:pos[w]=c
    rows=[{'word':w,'certificate':c} for w,c in sorted(pos.items())];assert check_all(rows)==len(rows)
    (d/'stats.json').write_text(json.dumps({'models':n,'targets':len(ws),'starts':len(data),'raw':len(hits),'witnesses':rows}))
if __name__=='__main__':run()
