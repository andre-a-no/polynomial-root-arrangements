from pathlib import Path
import gzip,random,subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
P=Path(__file__).resolve().parent
def run():
    base=set((P/'base.txt').read_text().split());rng=random.Random(49787);out=P/'numeric'
    rows=defaultdict(set)
    for f in (P.parent/'input49/rolle7_stage48/numeric').glob('*start*.gz'):
        for s in gzip.decompress(f.read_bytes()).decode().splitlines():
            if s[:28] in base:rows[s[:28]].add(s)
    chosen=[]
    for w in sorted(base):
        arr=sorted(rows[w]);rng.shuffle(arr);chosen+=arr[:12]
    rng.shuffle(chosen)
    def job(j):
        f=out/f'start{j}.txt';f.write_text(''.join(s+'\n' for s in chosen[j::4]))
        subprocess.run([P/'smooth49',f,out/f'height{j}.hits'],check=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(job,range(4)))
    print('numerical starts',len(chosen),flush=True)
if __name__=='__main__':run()
