from base55 import *
from search53 import both_shapes
from chart_run import halfspaces
from dbm54 import build as dbmbuild
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import subprocess
def run():
    mode=sys.argv[1];ws=ordered(mode)[:int(sys.argv[2])];d=W/mode;d.mkdir(exist_ok=True)
    fine=mode=='fine';rev=mode in ('mirror','fine');tmp=W/('bin_'+mode);tmp.mkdir(exist_ok=True)
    if mode=='implicit':
        from implicit55 import build
        binary=build(tmp)
    else:binary=dbmbuild(tmp,False,fine)
    sb=both_shapes();groups=defaultdict(list)
    for w in ws:
        t,q,p,flip=key(w,rev);groups[t].append((q,p,halfspaces(sb[w],flip)))
    def job(t):
        f=d/(t+'.in');c=f.with_suffix('.cuts');pr=f.with_suffix('.proof');items=sorted(groups[t])
        f.write_text(''.join(f'{t} {q} {p}\n' for q,p,cs in items))
        c.write_text(''.join(f'{t} {q} {p} {len(cs)}\n'+''.join(' '.join(map(str,[*r[:3],r[3]*(64 if fine else 1)]))+'\n' for r in cs) for q,p,cs in items))
        subprocess.run([binary,f,pr,'23000' if fine else '18000' if mode=='implicit' else '36000','80',c],check=True)
    with ThreadPoolExecutor(int(sys.argv[3]))as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
