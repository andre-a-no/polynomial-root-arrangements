"""Finish a checkpointed outer shard with disjoint parallel suffix ranges.

Run only after stopping the original writer. Its log is left untouched until
all suffix ranges finish successfully, then complete proof records are merged.
"""
import argparse
import gzip
import json
import multiprocessing
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from .quadratic_exact_fast import verify
from .quadratic_cores import encode_positions, universal_order, reflection_nodes

ROOT = Path(__file__).resolve().parents[1]


class OrderCover:
    def __init__(self, words):
        self.P=encode_positions(words);self.reach=universal_order();self.ref=reflection_nodes();self.cache={}
    def mask(self, edges):
        a=np.full((len(self.P)+7)//8,255,dtype=np.uint8);b=a.copy()
        for u,v in edges:
            if self.reach[u][v]:continue
            for x,y,target in ((u,v,a),(self.ref[v],self.ref[u],b)):
                if (x,y) not in self.cache:self.cache[x,y]=np.packbits(self.P[:,x]<self.P[:,y])
                target &= self.cache[x,y]
        return np.unpackbits(a|b)[:len(self.P)].astype(bool)


def run_suffix(job):
    from .quadratic_feas import Solver
    shard, outer_workers, part, parts, first, words, active_list = job
    out=ROOT/'results/stage3';path=out/f'quadratic_suffix_{shard}_{outer_workers}_{part}_{parts}.jsonl'
    active=np.array(active_list,dtype=bool);cover=OrderCover(words);solver=Solver()
    attempted=certificates=failed=covered=0;started=time.monotonic()
    with open(path,'w') as stream:
        for i,w in enumerate(words):
            if not active[i]:covered+=1
            else:
                result,status=solver.solve(w);attempted+=1
                if status not in (0,2):
                    failed+=1;stream.write(json.dumps({'type':'numerical_failure','word':w,'status':status},separators=(',',':'))+'\n')
                if result:
                    certificates+=1;active &= ~cover.mask(result['edges'])
                    stream.write(json.dumps(dict(type='certificate',word=w,**result),separators=(',',':'))+'\n')
            stats={'first_in_outer_shard':first,'done':i+1,'total':len(words),'attempted':attempted,
                   'certificates':certificates,'covered_or_prior':covered,'numerical_failures':failed,
                   'seconds':round(time.monotonic()-started,2),'part':part,'parts':parts}
            if (i+1)%100==0 or i+1==len(words):
                stream.flush();path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n')
        if not words:stats={'first_in_outer_shard':first,'done':0,'total':0,'attempted':0,'certificates':0,'covered_or_prior':0,'numerical_failures':0,'seconds':0,'part':part,'parts':parts}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n')
    return stats


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--shard',type=int,required=True)
    parser.add_argument('--workers',type=int,default=8);parser.add_argument('--suffix-workers',type=int,default=8)
    args=parser.parse_args();out=ROOT/'results/stage3'
    path=out/f'full_quadratic_{args.shard}_{args.workers}.jsonl'
    data=path.read_bytes()
    if data and not data.endswith(b'\n'):raise ValueError('Original log has an incomplete line; repair before resuming')
    records=[json.loads(line) for line in data.splitlines() if line]
    checkpoints=[r for r in records if r['type']=='checkpoint'];last=max(checkpoints,key=lambda r:r['done']);done=last['done']
    with gzip.open(out/'after_primitive_d5.txt.gz','rt') as f:allwords=[w.strip() for w in f]
    lo=len(allwords)*args.shard//args.workers;hi=len(allwords)*(args.shard+1)//args.workers
    words=allwords[lo:hi];remaining=words[done:]
    if not remaining:raise ValueError('Outer shard is already complete')
    active=~np.load(out/'verified_scan_exclusions.npy')[lo+done:hi];cover=OrderCover(remaining)
    oldcerts=0
    for r in records:
        if r['type']!='certificate':continue
        edges=verify(r['word'],r['certificate']);oldcerts+=1
        if [list(e) for e in edges]!=r['edges']:raise ValueError('Original exact trace mismatch')
        active &= ~cover.mask(edges)
    print('Parallel suffix:',len(remaining),'pairs,',int(active.sum()),'not already excluded, offset',done,flush=True)
    jobs=[];ranges=[]
    for part in range(args.suffix_workers):
        start=len(remaining)*part//args.suffix_workers;end=len(remaining)*(part+1)//args.suffix_workers
        ranges.append([done+start,done+end])
        jobs.append((args.shard,args.workers,part,args.suffix_workers,done+start,remaining[start:end],active[start:end].tolist()))
    manifest={'outer_shard':args.shard,'outer_workers':args.workers,'outer_total':len(words),
              'completed_prefix':done,'suffix_ranges':ranges,'suffix_pairs':len(remaining),
              'previous_certificates_replayed':oldcerts,'active_suffix_pairs':int(active.sum()),'merged':False}
    manifest_path=out/f'quadratic_suffix_{args.shard}_{args.workers}_manifest.json'
    manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
    with ProcessPoolExecutor(max_workers=args.suffix_workers,mp_context=multiprocessing.get_context('spawn')) as pool:
        stats=list(pool.map(run_suffix,jobs))
    if any(s['done']!=s['total'] for s in stats) or sum(s['done'] for s in stats)!=len(remaining):
        raise ValueError('Incomplete parallel suffix')
    # The original file must still be the checkpoint snapshot we read.
    if path.read_bytes()!=data:raise ValueError('Original shard had another active writer')
    with open(path,'a') as stream:
        for part in range(args.suffix_workers):
            partial=out/f'quadratic_suffix_{args.shard}_{args.workers}_{part}_{args.suffix_workers}.jsonl'
            stream.write(partial.read_text())
        final={'done':len(words),'total':len(words),'start':args.shard,'workers':args.workers,
               'attempted_this_run':last.get('attempted_this_run',0)+sum(s['attempted'] for s in stats),
               'certificates':oldcerts+sum(s['certificates'] for s in stats),
               'covered_or_prior':last.get('covered_or_prior',0)+sum(s['covered_or_prior'] for s in stats),
               'numerical_failures':last.get('numerical_failures',0)+sum(s['numerical_failures'] for s in stats),
               'parallel_suffix_manifest':manifest_path.name}
        stream.write(json.dumps(dict(type='checkpoint',**final),separators=(',',':'))+'\n')
    manifest['merged']=True;manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
    path.with_suffix('.progress.json').write_text(json.dumps(final)+'\n')
    path.with_suffix('.stats.json').write_text(json.dumps(final,indent=2)+'\n')
    print('Completed outer shard',json.dumps(final),flush=True)


if __name__=='__main__':main()
