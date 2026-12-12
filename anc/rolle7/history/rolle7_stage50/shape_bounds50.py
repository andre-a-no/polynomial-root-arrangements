from base50 import *
from order50 import both
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from functools import lru_cache
import random,numpy as np
from marker49 import get
import lp49
@lru_cache(maxsize=1)
def vectors():
    ds=set()
    for a in range(4):
        for b in range(4):
            if a<=b and b-a<3:ds.add(tuple(int(a<=j<=b) for j in range(4)))
            if a!=b:
                for k in (1,2):ds.add(tuple(k*(j==a)-(j==b) for j in range(4)))
    return sorted(ds|{tuple(-x for x in d) for d in ds})
def obj(w):
    ix=[i for i,c in enumerate(w) if c=='2']
    B=np.array([[int(a<=i<b) for i in range(27)] for a,b in zip(ix,ix[1:])]);return np.asarray(vectors())@B,B.sum(axis=0)
def choose():
    from collections import defaultdict
    geo=set()
    for nm in ['treechecks','directchecks','complementchecks','hiddenchecks']:
        for f in (P/nm).glob('*.verified'):geo.update(f.read_text().splitlines())
    closed={w for w in base() if ' '.join(map(str,both(w)[:3])) in geo}
    unseen=set((P/'shape.misses').read_text().split())
    fam=set((P/'families.targets').read_text().split())
    gs=defaultdict(list);rng=random.Random(50042024)
    for w in base():
        if w not in closed:gs[both(w)[0]].append(w)
    rows=set()
    for t,ws in sorted(gs.items()):
        rng.shuffle(ws);rows.update(set(ws)&fam);rows.update([w for w in ws if w in unseen][:50]);rows.update([w for w in ws if w not in unseen][:9])
    return sorted(rows)
def gen(arg):
    i,rows=arg;lp49.matrices=get;lp49.directions=vectors;lp49.objectives=obj
    with gzip.open(P/'shape_lp'/f'{i:02}.jsonl.gz','wt')as f:
        for w in rows:f.write(json.dumps(lp49.solve(w),separators=(',',':'))+'\n')
if __name__=='__main__':
    rows=choose();(P/'chart.targets').write_text(''.join(w+'\n' for w in rows));(P/'shape_lp').mkdir(exist_ok=True)
    with ProcessPoolExecutor(5)as pool:list(pool.map(gen,[(i,rows[i::16]) for i in range(16)]))
    (P/'shape_lp.done').write_text('complete\n');print(len(rows),len(vectors()),flush=True)
