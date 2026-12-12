from order50 import *
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import subprocess,random
def main():
    sh=P/'hidden';sh.mkdir(exist_ok=True);absent=set((P/'shape.misses').read_text().split());families=set((P/'families.targets').read_text().split());rng=random.Random(500731)
    gs=defaultdict(list)
    for w in base():
        t,q,p,_=both(w)
        if any(((q>>i)^(q>>(i+1)))&1 and ((p>>i)&3) in (0,3) and (p>>i&1)!=(q>>i&1) for i in range(14)):gs[t].append(w)
    rows=set()
    for t,ws in sorted(gs.items()):
        rng.shuffle(ws);rows.update([w for w in ws if w not in absent][:24]);rows.update([w for w in ws if w in absent][:8]);rows.update(set(ws)&families)
    (P/'hidden.targets').write_text(''.join(w+'\n' for w in sorted(rows)))
    def job(t):
        items=sorted(both(w)[:3] for w in gs[t] if w in rows);f=sh/(t+'.in');f.write_text(''.join(f'{a} {q} {p}\n' for a,q,p in items))
        subprocess.run([P/'hidden50',f,f.with_suffix('.proof'),'11500','40'],check=True)
    with ThreadPoolExecutor(5)as pool:list(pool.map(job,sorted(gs,key=lambda t:-min(25,len(gs[t])))))
    (P/'hidden.done').write_text('complete\n')
if __name__=='__main__':main()
