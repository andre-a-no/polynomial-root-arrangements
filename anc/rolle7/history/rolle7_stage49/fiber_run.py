from numeric49 import P
import random,subprocess
from concurrent.futures import ThreadPoolExecutor
seeds=set()
for f in (P/'numeric').glob('start*.txt'):
    for row in f.read_text().splitlines():
        w,k,t,*r=row.split()
        if t=='critical':r=r[:6]
        seeds.add(' '.join(r))
data=sorted(seeds);random.Random(499).shuffle(data)
def run(i):
    path=P/'numeric'/f'fiber{i}.txt';path.write_text('\n'.join(data[i::4])+'\n')
    subprocess.run([P/'fiber49',P/'base.txt',path,P/'numeric'/f'height_fiber{i}.hits'],check=True)
with ThreadPoolExecutor(4) as pool:list(pool.map(run,range(4)))
