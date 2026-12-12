"""Refine the three near-boundary proposals by local integration in critical-point gaps."""
from base55 import *
from random import Random
import subprocess,math
from heights_exact import get_cert
from positive_checks import check_all
def run():
    rng=Random(55017);d=W/'polish';d.mkdir(exist_ok=True);data=[]
    for f in sorted((W/'positive').glob('*.hits')):
        for line in f.read_text().splitlines():
            w,*r=line.split();r=list(map(int,r));base=[y-x for x,y in zip(r,r[1:])]
            for i in range(600):
                sigma=(0,.005,.03,.18,.6,1.3)[i%6];ds=[x*math.exp(sigma*rng.gauss(0,1)) for x in base]
                q=[0]
                for x in ds:q.append(q[-1]+x/sum(ds))
                data.append(' '.join(map(str,[w,0,'local',*q,0])))
    (d/'in').write_text('\n'.join(data)+'\n');exe=d/'search'
    subprocess.run(['g++','-O3','-std=c++17',S49/'smooth49.cpp','-o',exe],check=True)
    subprocess.run([exe,d/'in',d/'hits'],check=True);pos={}
    for l in (d/'hits').read_text().splitlines():
        w,*z=l.split();c=get_cert(w,list(map(int,z)))
        if c:pos[w]=c
    rows=[{'word':w,'certificate':c} for w,c in sorted(pos.items())];assert check_all(rows)==len(rows)
    (d/'stats.json').write_text(json.dumps({'starts':len(data),'raw':len((d/'hits').read_text().splitlines()),'witnesses':rows}))
if __name__=='__main__':run()
