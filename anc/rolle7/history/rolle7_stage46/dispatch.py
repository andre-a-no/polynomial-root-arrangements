"""One exact search per derivative order, with a conservative per-family budget."""
import argparse,concurrent.futures,hashlib,subprocess
from pathlib import Path
from prev_restore44 import signature
R=Path(__file__).resolve().parent
def groups(words,opposite=False):
    data={}
    for word in words:
        t,m=(max if opposite else min)(signature(word),signature(word[::-1]))
        data.setdefault(t,[]).append((word,m))
    return data
def execute(source,out,binary,depth,cap,workers,opposite=False,limit=0,mode='search'):
    allgroups=groups(source.read_text().splitlines(),opposite)
    ordered=sorted(allgroups,key=lambda t:(-len(allgroups[t]),t))[:limit or None]
    out.mkdir(exist_ok=True,parents=True)
    def job(t):
        names=allgroups[t];plan=out/(t+'.plan');log=out/(t+'.log');accepted=out/(t+'.accepted')
        plan.write_text(''.join(f'{t} {w} {m}\n' for w,m in names))
        with log.open('w') as stream:
            cmd=[binary,plan,str(depth),out/(t+'.tmp'),mode]
            if mode=='search':cmd.append(str(cap))
            subprocess.run(cmd,check=True,stderr=stream)
        (out/(t+'.tmp')).replace(accepted)
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:list(pool.map(job,ordered))
    output=sorted(w for p in out.glob('*.accepted') for w in p.read_text().splitlines())
    assert len(set(output))==len(output) and set(output)<=set(source.read_text().splitlines())
    (out/'union.txt').write_text(''.join(w+'\n' for w in output))
    print(mode,depth,len(ordered),len(output),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for arg in ['source','out','binary']:a.add_argument(arg,type=Path)
    for arg in ['depth','cap','workers']:a.add_argument(arg,type=int)
    a.add_argument('--reverse',action='store_true');a.add_argument('--limit',type=int,default=0);a.add_argument('--mode',default='search')
    v=a.parse_args();execute(v.source,v.out,v.binary.resolve(),v.depth,v.cap,v.workers,v.reverse,v.limit,v.mode)
