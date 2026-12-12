from pathlib import Path
from regions import project,R
from concurrent.futures import ThreadPoolExecutor
import subprocess
def run(cases,band,dest,binary,checking=False,workers=4):
    dest=Path(dest);dest.mkdir(exist_ok=True,parents=True);by={}
    for t,m in cases:by.setdefault(t,set()).add(m)
    def job(t):
        source=dest/(t+'.in');out=dest/(t+'.out')
        source.write_text(''.join(f'{t} {t}_{m} {m}\n' for m in sorted(by[t])))
        with (dest/(t+'.log')).open('w') as stream:
            subprocess.run([binary,source,'34',out,'independent' if checking else 'search','0' if checking else '120000','0',str(band)],check=True,stderr=stream)
        if checking:assert set(out.read_text().split())=={f'{t}_{m}' for m in by[t]}
    with ThreadPoolExecutor(workers) as pool:list(pool.map(job,sorted(by,key=lambda t:-len(by[t]))))
    return sorted((t,int(m)) for p in dest.glob('*.out') for t,m in (s.split('_') for s in p.read_text().split()))
def run_all():
    from dynamic import dictionary
    base=(R/'base.txt').read_text().splitlines();original=dictionary((R/'regional/verified.tsv').read_text().splitlines())
    cases={project(v,0,5) for w in base for v in [w,w[::-1]]};dst=R/'bands';dst.mkdir(exist_ok=True);summary=[]
    for j in (0,7,3,5,1,6,2,4):
        # The existing certificate already handles boxes with q <= 1/k.
        relevant={c for c in cases if original.get((5,0,*c),1000)*(j+1)>8}
        v=run(relevant,j,dst/f'b{j}',R/'bands48')
        ok=run(v,j,dst/f'v{j}',R/'bands_check48',True) if v else []
        assert ok==v;summary.extend((j,t,m) for t,m in v)
        (dst/'verified.tmp').write_text(''.join(' '.join(map(str,row))+'\n' for row in summary));(dst/'verified.tmp').replace(dst/'verified.tsv')
        print('band',j,'cases',len(relevant),'proved',len(v),flush=True)
    (dst/'done').write_text('complete\n')
if __name__=='__main__':run_all()
