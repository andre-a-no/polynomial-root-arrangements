from base50 import *
from collections import Counter
import csv
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from marker49 import get
import lp49

def targets():
    ws=base();u={r['tail'] for r in csv.DictReader((OLD/'results/derivative_families.tsv').open(),delimiter='\t') if r['status49']=='unresolved'}
    counts=Counter(min(signature(w)[0],signature(w[::-1])[0]) for w in ws)
    keys=sorted(counts,key=lambda t:(-counts[t],t))
    chosen=set(w for w in ws if signature(w)[0] in u)
    for t in keys:
        chosen.update(w for w in ws if min(signature(w)[0],signature(w[::-1])[0])==t)
        if len(chosen)>=1350:break
    return sorted(chosen)
def worker(arg):
    i,rows=arg;lp49.matrices=get
    with gzip.open(P/'layers'/f'{i:02}.jsonl.gz','wt',compresslevel=3)as f:
        for w in rows:f.write(json.dumps(lp49.solve(w),separators=(',',':'))+'\n')
if __name__=='__main__':
    rows=targets();(P/'mixed.targets').write_text(''.join(w+'\n' for w in rows));(P/'layers').mkdir(exist_ok=True)
    with ProcessPoolExecutor(5) as pool:list(pool.map(worker,[(i,rows[i::16]) for i in range(16)]))
    (P/'layers.done').write_text('complete\n');print(len(rows),'all-layer projections',flush=True)
