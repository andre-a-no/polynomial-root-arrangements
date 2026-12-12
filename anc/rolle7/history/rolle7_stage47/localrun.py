from pathlib import Path
import subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from prev_restore44 import signature
R=Path(__file__).resolve().parent
def plans(rows):
    groups={}
    for w in rows:
        assert len(w)==28 and w.endswith('6543210')
        t,m=signature(w);groups.setdefault(t[:15],[]).append((w,m%2**15))
    return groups
def run(rows,dest,depth,cap,audit,workers):
    groups=plans(rows);dest.mkdir(exist_ok=True,parents=True)
    def job(t):
        p=dest/(t+'.in');f=dest/(t+'.out');p.write_text(''.join(f'{t} {w} {m}\n' for w,m in groups[t]))
        with (dest/(t+'.log')).open('w') as stream:subprocess.run([R/'cluster',p,str(depth),f,'audit' if audit else 'search',str(cap)],stderr=stream,check=True)
    with ThreadPoolExecutor(workers) as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
    checked=sorted(w for p in dest.glob('*.out') for w in p.read_text().splitlines());assert len(set(checked))==len(checked) and set(checked)<=set(rows)
    (dest/'union.txt').write_text(''.join(w+'\n' for w in checked));return checked
if __name__=='__main__':
    source,dest,depth,cap,audit,workers=sys.argv[1:]
    words=Path(source).read_text().splitlines();result=run(words,Path(dest),int(depth),int(cap),bool(int(audit)),int(workers));print(dest,len(words),len(result),flush=True)
