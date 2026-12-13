from base51 import *
from shape_bounds50 import obj,vectors
from marker49 import get
from support50 import check
import lp49
from concurrent.futures import ProcessPoolExecutor
def shard(item):
    j,words=item;lp49.matrices=get;lp49.directions=vectors;lp49.objectives=obj
    with gzip.open(P/'newlp'/f'{j:02}.gz','wt',compresslevel=3)as f:
        for w in words:f.write(json.dumps(lp49.solve(w),separators=(',',':'))+'\n')
def run():
    old=set(lines(S50/'runs/chart.targets.gz'));allw=base();todo=[w for w in allw if w not in old]
    (P/'newlp').mkdir(exist_ok=True)
    with ProcessPoolExecutor(5)as pool:list(pool.map(shard,[(i,todo[i::20]) for i in range(20)]))
    (P/'lp.done').write_text('complete\n');print(len(todo),'new word projections',flush=True)
if __name__=='__main__':run()
