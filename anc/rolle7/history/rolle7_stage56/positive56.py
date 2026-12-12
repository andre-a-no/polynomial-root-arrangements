from base56 import *
from random import Random
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from prev_certify_new import bracket_certificate
from controls import verify
import subprocess
def run():
    d=W/'positive';d.mkdir(exist_ok=True);binary=d/'seek';subprocess.run(['g++','-O3','-std=c++17',P/'positive56.cpp','-o',binary],check=True)
    ws=set(words());near=defaultdict(set);rng=Random(56532);count=0
    for f in (S49/'numeric').glob('*.txt.gz'):
        for line in lines(f):
            v,dist,kind,*z=line.split()
            if v in ws and int(dist)>0:
                x=tuple(map(float,z));assert len(x)==7
                if all(a<b for a,b in zip(x,x[1:])):near[v].add((int(dist),x))
    starts=[]
    for w in sorted(ws):
        seeds=[x for _,x in sorted(near[w])[:5]]
        if not seeds:seeds=[tuple(j/6 for j in range(7))]
        for i in range(6):
            r=seeds[i%len(seeds)];g=[(y-x)*math.exp((0 if i<len(seeds) else .55)*rng.gauss(0,1)) for x,y in zip(r,r[1:])]
            rows=[0]
            for a in g:rows.append(rows[-1]+a/sum(g))
            starts.append(' '.join(map(str,[w,*rows])))
    rng.shuffle(starts);workers=int(sys.argv[1])
    def job(j):
        f=d/f'{j}.in';f.write_text('\n'.join(starts[j::workers])+'\n');o=f.with_suffix('.hits');subprocess.run([binary,f,o],check=True);return o.read_text().splitlines()
    with ThreadPoolExecutor(workers)as pool:hits=sum(pool.map(job,range(workers)),[])
    pos={}
    for l in hits:
        w,*z=l.split();c=[1];a=list(map(int,z))
        for x in a:c=[u-x*v for u,v in zip(c+[0],[0]+c)]
        res=bracket_certificate(c,max(a),76)
        if res and res[0]==w:verify(*res);pos[w]=res[1]
    (d/'results.json').write_text(json.dumps({'targets':len(ws),'starts':len(starts),'raw':len(hits),'witnesses':[{'word':w,'certificate':c} for w,c in sorted(pos.items())]}))
if __name__=='__main__':run()
