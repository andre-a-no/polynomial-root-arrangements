from order50 import *
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import subprocess
sh=P/'complement';sh.mkdir(exist_ok=True)
original=set((P/'shape.misses').read_text().split());already=set((P/'direct.targets').read_text().split())
geo=set()
for f in (P/'treechecks').glob('*.verified'):
    for row in f.read_text().splitlines():
        t,q,p=row.split();geo.add((t,int(q),int(p)))
rows=sorted(w for w in original-already if both(w)[:3] not in geo)
(P/'complement.targets').write_text(''.join(w+'\n' for w in rows))
gs=defaultdict(list)
for w in rows:
    a,q,p,_=both(w);gs[a].append((q,p))
def job(t):
    f=sh/(t+'.in');f.write_text(''.join(f'{t} {q} {p}\n' for q,p in sorted(gs[t])))
    subprocess.run([P/'direct50',f,f.with_suffix('.proof'),'15500','42'],check=True)
with ThreadPoolExecutor(5)as pool:list(pool.map(job,sorted(gs,key=lambda t:-len(gs[t]))))
(P/'complement.done').write_text('complete\n')
