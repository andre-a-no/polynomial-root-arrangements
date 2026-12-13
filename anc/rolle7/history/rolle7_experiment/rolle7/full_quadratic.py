"""Checkpointed exhaustive quadratic pass over the previous unresolved set.

Every seed is either attempted or covered by an exact previously verified
certificate. Failed numerical attempts remain unresolved. Output is JSONL
and is flushed regularly so an interrupted run is resumable.
"""
import argparse,gzip,json,time,warnings
from pathlib import Path
import numpy as np
from .quadratic_feas import Solver
from .quadratic import verify
from .quadratic_cores import encode_positions,universal_order,reflection_nodes
from .primitive import signature

ROOT=Path(__file__).resolve().parents[1]

def main():
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,required=True);ap.add_argument('--workers',type=int,default=8)
    ap.add_argument('--input',default='results/stage3/after_primitive_d5.txt.gz');ap.add_argument('--recheck',action='store_true');a=ap.parse_args()
    out=ROOT/'results/stage3';path=out/f'full_quadratic_{a.start}_{a.workers}.jsonl'
    with gzip.open(ROOT/a.input,'rt') as f:allwords=[w.strip() for w in f]
    # Contiguous shards allow nearby words to reuse an LP basis.
    lo=len(allwords)*a.start//a.workers;hi=len(allwords)*(a.start+1)//a.workers;words=allwords[lo:hi]
    P=encode_positions(words);active=np.ones(len(words),dtype=bool);reach=universal_order();ref=reflection_nodes()
    masks={};bad=set();scanned=set();solver=Solver();done=attempted=excluded=covered=failed=0;t=time.monotonic();shared_version=None
    def mask_for(edges):
        result=np.ones((len(words)+7)//8,dtype=np.uint8)*255
        mirror=result.copy()
        for u,v in edges:
            if reach[u][v]:continue
            for x,y,target in ((u,v,result),(ref[v],ref[u],mirror)):
                if (x,y) not in masks:masks[x,y]=np.packbits(P[:,x]<P[:,y])
                target &= masks[x,y]
        return np.unpackbits(result|mirror)[:len(words)].astype(bool)
    def refresh_bad():
        nonlocal shared_version,active
        for p in out.glob('primitive_d*_p*_*_*.jsonl.gz'):
            if p.name in scanned or not p.with_suffix('.stats.json').exists():continue
            with gzip.open(p,'rt') as f:
                for line in f:
                    r=json.loads(line);bad.add((r['tail'],r['sign']));bad.add((r['tail'][::-1],-r['sign']))
            scanned.add(p.name)
        shared=out/'verified_scan_exclusions.npy'
        if shared.exists() and shared.stat().st_mtime_ns!=shared_version:
            shared_version=shared.stat().st_mtime_ns;mask=np.load(shared)
            if len(mask)!=len(allwords):raise ValueError('Shared exclusion coverage has wrong length')
            active &= ~mask[lo:hi]
    if path.exists():
        with open(path) as f:
            for line in f:
                r=json.loads(line)
                if r['type']=='checkpoint':done=max(done,r['done']);continue
                if r['type']=='certificate':
                    edges=verify(r['word'],r['certificate']);active &= ~mask_for(edges);excluded+=1
    refresh_bad()
    if a.recheck:done=0
    with open(path,'a') as f:
        for i in range(done,len(words)):
            w=words[i]
            if not active[i]:covered+=1
            elif signature(w) in bad:covered+=1
            else:
                result,status=solver.solve(w);attempted+=1
                if status not in (0,2):
                    failed+=1;f.write(json.dumps({'type':'numerical_failure','word':w,'status':status},separators=(',',':'))+'\n')
                if result:
                    excluded+=1;active &= ~mask_for(result['edges'])
                    f.write(json.dumps(dict(type='certificate',word=w,**result),separators=(',',':'))+'\n')
            done=i+1
            if done%100==0 or done==len(words):
                stats={'done':done,'total':len(words),'attempted_this_run':attempted,'certificates':excluded,'covered_or_prior':covered,
                       'numerical_failures':failed,'seconds':round(time.monotonic()-t,2),'start':a.start,'workers':a.workers}
                f.write(json.dumps(dict(type='checkpoint',**stats),separators=(',',':'))+'\n');f.flush()
                path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n')
                if done%1000==0:refresh_bad();print(stats,flush=True)
        path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
