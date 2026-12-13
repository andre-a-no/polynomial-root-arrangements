from base51 import *
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from chart_run import halfspaces
from shape_bounds50 import vectors
import subprocess,time
def read_proofs(old_only=False):
    names=[S50/'runs/chart.multipliers.jsonl.gz']
    if not old_only:names+=sorted((P/'newlp').glob('*.gz'))
    bounds={}
    for path in names:
        with gzip.open(path,'rt')as f:
            for w,proof in map(json.loads,f):
                v=[min(d)*65536 for d in vectors()]
                for j,b,*_ in proof:v[j]=b
                bounds[w]=v
    return bounds
def go(mode,rows,mirror,binary,budget,depth,workers=6,bounds=None):
    if bounds is None:
        while not (P/'lp.done').exists():time.sleep(2)
        bounds=read_proofs()
    (P/(mode+'.targets')).write_text(''.join(w+'\n' for w in sorted(set(rows))))
    folder=P/mode;folder.mkdir(exist_ok=True);groups=defaultdict(list)
    for w in sorted(rows):
        t,q,p,flip=key(w,mirror);groups[t].append((q,p,halfspaces(bounds[w],flip)))
    def job(t):
        items=sorted(groups[t]);f=folder/(t+'.in');c=f.with_suffix('.cuts');pr=f.with_suffix('.proof')
        f.write_text(''.join(f'{t} {q} {p}\n' for q,p,rs in items))
        c.write_text(''.join(f'{t} {q} {p} {len(rs)}\n'+''.join(' '.join(map(str,row))+'\n' for row in rs) for q,p,rs in items))
        subprocess.run([P/binary,f,pr,str(budget),str(depth),c],check=True)
    with ThreadPoolExecutor(workers)as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
    (P/(mode+'.done')).write_text('complete\n');print(mode,len(rows),flush=True)
if __name__=='__main__':
    mode=sys.argv[1];old=set(lines(S50/'runs/chart.targets.gz'));ws=base()
    if mode=='reflect':go(mode,[w for w in ws if w in old],True,'chart',32000,48,5,read_proofs(True))
    if mode=='fresh':go(mode,[w for w in ws if w not in old],False,'chart',27000,47,5)
