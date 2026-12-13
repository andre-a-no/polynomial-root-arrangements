from order50 import *
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import subprocess
def main():
    sh=P/'primitive';sh.mkdir(exist_ok=True);absent=set((P/'shape.misses').read_text().split());gs=defaultdict(set)
    for w in absent:
        t,q,p,_=both(w);gs[t].add((q,p))
    def job(t):
        f=sh/(t+'.in');f.write_text(''.join(f'{t} {q} {p}\n' for q,p in sorted(gs[t])))
        subprocess.run([P/'primitive50',f,f.with_suffix('.proof'),'8500','38'],check=True)
    with ThreadPoolExecutor(5)as pool:list(pool.map(job,sorted(gs,key=lambda t:-len(gs[t]))))
    (P/'primitive.done').write_text('complete\n')
if __name__=='__main__':main()
