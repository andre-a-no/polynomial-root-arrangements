from extra import *
from distances import pairs,distrows
import time,os
def load_dist():
    ds={}
    for f in (P/'distance_lp').glob('*.gz'):
        with gzip.open(f,'rt')as h:
            for w,proof in map(json.loads,h):
                t=pairs(w);v=[min(0,s)*65536 for a,b,s in t]
                for i,b,*_ in proof:v[i]=b
                ds[w]=(t,v)
    return ds
def run():
    while not (P/'distance_lp.done').is_file():time.sleep(2)
    ds=load_dist();ws=(P/'distance.words').read_text().split();bounds=read_proofs()
    for mode,rev in [('dist',False),('dist_reverse',True)]:
        if rev:ws=sorted(set(ws)-claims('dist',False))
        folder=P/mode;folder.mkdir(exist_ok=True);groups=defaultdict(list)
        (P/(mode+'.targets')).write_text(''.join(w+'\n' for w in sorted(ws)))
        for w in ws:
            t,q,p,flip=key(w,rev);groups[t].append((q,p,halfspaces(bounds[w],flip),distrows(*ds[w],flip)))
        def job(t):
            rows=sorted(groups[t]);f=folder/(t+'.in');c=f.with_suffix('.cuts');pr=f.with_suffix('.proof');d=f.with_suffix('.dist')
            f.write_text(''.join(f'{t} {q} {p}\n' for q,p,rs,dr in rows))
            for path,k in [(c,2),(d,3)]:
                path.write_text(''.join(f'{t} {r[0]} {r[1]} {len(r[k])}\n'+''.join(' '.join(map(str,row))+'\n' for row in r[k]) for r in rows))
            subprocess.run([P/'dist_chart',f,pr,'20000','50',c,d],check=True)
        with ThreadPoolExecutor(5)as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
        (P/(mode+'.done')).touch();print(mode,len(ws),flush=True)
if __name__=='__main__':run()
