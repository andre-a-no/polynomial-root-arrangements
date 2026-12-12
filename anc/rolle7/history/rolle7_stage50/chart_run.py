from shape_bounds50 import *
from collections import defaultdict
import math,subprocess,time
from concurrent.futures import ThreadPoolExecutor
def halfspaces(bounds,flip):
    rows={}
    for d,bound in zip(vectors(),bounds):
        if bound<=min(d)*65536:continue
        if flip:d=d[::-1]
        a=tuple(j-k for j,k in zip(d,d[1:]));g=math.gcd(*a);key=tuple(x//g for x in a)
        rows[key]=max(rows.get(key,-10**9),(bound-65536*d[-1])//g)
    return [(*k,v) for k,v in sorted(rows.items())]
def main():
    sh=P/'chart';sh.mkdir(exist_ok=True)
    while not (P/'shape_lp.done').exists():time.sleep(2)
    gs=defaultdict(list)
    for f in sorted((P/'shape_lp').glob('*.gz')):
        with gzip.open(f,'rt')as h:
            for w,proof in map(json.loads,h):
                t,q,p,flip=both(w);values=[min(v)*65536 for v in vectors()]
                for j,b,*_ in proof:values[j]=b
                gs[t].append((q,p,halfspaces(values,flip)))
    def job(t):
        inp=sh/(t+'.in');cs=inp.with_suffix('.cuts');v=sorted(gs[t])
        inp.write_text(''.join(f'{t} {q} {p}\n' for q,p,rs in v))
        cs.write_text(''.join(f'{t} {q} {p} {len(rs)}\n'+''.join(' '.join(map(str,row))+'\n' for row in rs) for q,p,rs in v))
        subprocess.run([P/'chart50',inp,inp.with_suffix('.proof'),'20000','45',cs],check=True)
    with ThreadPoolExecutor(5)as pool:list(pool.map(job,sorted(gs,key=lambda t:-len(gs[t]))))
    (P/'chart.done').write_text('complete\n')
if __name__=='__main__':main()
