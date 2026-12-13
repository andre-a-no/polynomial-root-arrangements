"""Generate exact signed constraints from the residual and run independent tail groups."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import subprocess
from restore44 import signature, restore_word

ROOT=Path(__file__).resolve().parent

def make_groups(words):
    groups=defaultdict(list)
    for w in words:
        assert len(w)==28 and w<w[::-1]
        for j in range(6):
            a,b=str(j),str(j+1)
            assert ''.join(c for c in w if c in (a,b))==a+(b+a)*(6-j)
        tail,mask=min(signature(w),signature(w[::-1]))
        rebuilt=restore_word(tail,mask)
        assert w==min(rebuilt,rebuilt[::-1])
        groups[tail].append((w,mask))
    return groups

def run(words,folder,depth,workers,mode,limit=0):
    groups=make_groups(words)
    groups=sorted(groups.items(),key=lambda x:(-len(x[1]),x[0]))[:limit or None]
    folder.mkdir(parents=True,exist_ok=True)
    jobs=[[] for _ in range(workers)]
    for i,item in enumerate(groups):jobs[i%workers].append(item)
    def job(item):
        i,items=item
        inp=folder/f'{i}.plan'
        inp.write_text(''.join(f'{t} {w} {m}\n' for t,rows in items for w,m in rows))
        with (folder/f'{i}.log').open('w') as log:
            subprocess.run([ROOT/('replay' if mode=='independent' else 'cover'),inp,str(depth),folder/f'{i}.excluded',mode],stderr=log,check=True)
    with ThreadPoolExecutor(workers) as pool:list(pool.map(job,enumerate(jobs)))
    paths=sorted(folder.glob('*.excluded'))
    out=[w for p in paths for w in p.read_text().splitlines()]
    assert len(set(out))==len(out) and set(out)<=set(words)
    return sorted(out)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path);p.add_argument('folder',type=Path);p.add_argument('depth',type=int)
    p.add_argument('--workers',type=int,default=7);p.add_argument('--mode',choices=['search','audit','independent'],default='search');p.add_argument('--limit',type=int,default=0)
    args=p.parse_args()
    words=gzip.open(args.source,'rt').read().splitlines() if args.source.suffix=='.gz' else args.source.read_text().splitlines()
    result=run(words,args.folder,args.depth,args.workers,args.mode,args.limit)
    (args.folder/'union.txt').write_text(''.join(w+'\n' for w in result))
    print(args.mode,args.depth,len(result),flush=True)
