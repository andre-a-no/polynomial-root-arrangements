from order50 import *
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
import subprocess
def main():
    sh=P/'direct';sh.mkdir(exist_ok=True);absent=set((P/'shape.misses').read_text().split())
    # Choose representatives uniformly across derivative tails plus all currently undecided families.
    families=set((P/'families.targets').read_text().split());gs=defaultdict(list)
    for w in sorted(absent):gs[both(w)[0]].append(w)
    import random
    rng=random.Random(500791);targets=set()
    for t,ws in sorted(gs.items()):rng.shuffle(ws);targets.update(ws[:28]);targets.update(set(ws)&families)
    (P/'direct.targets').write_text(''.join(w+'\n' for w in sorted(targets)))
    def job(t):
        items=sorted(both(w)[:3] for w in gs[t] if w in targets);f=sh/(t+'.in')
        f.write_text(''.join(f'{a} {q} {p}\n' for a,q,p in items))
        subprocess.run([P/'direct50',f,f.with_suffix('.proof'),'22000','43'],check=True)
    with ThreadPoolExecutor(5)as pool:list(pool.map(job,sorted(gs,key=lambda t:-min(28,len(gs[t])))))
    (P/'direct.done').write_text('complete\n')
if __name__=='__main__':main()
