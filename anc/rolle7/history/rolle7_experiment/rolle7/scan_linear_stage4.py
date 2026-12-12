"""Finite, checkpointed passes for new exact linear-certificate families."""
import argparse,gzip,json,time
from pathlib import Path
import numpy as np
from .finish_quadratic import OrderCover

ROOT=Path(__file__).resolve().parents[1]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--model',choices=('metric','polar'),required=True)
    ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--limit',type=int,default=10000000);ap.add_argument('--input',default='results/stage3/unresolved_canonical.txt.gz')
    ap.add_argument('--tag',default='full');ap.add_argument('--seconds',type=float,default=3);a=ap.parse_args()
    if a.model=='metric':from . import joint_metric as module
    else:from . import polar_mean as module
    out=ROOT/'results/stage4';out.mkdir(exist_ok=True);path=out/f'linear_{a.model}_{a.tag}_{a.start}_{a.workers}.jsonl'
    with gzip.open(ROOT/a.input,'rt') as f:allwords=[w.strip() for w in f]
    lo=len(allwords)*a.start//a.workers;hi=len(allwords)*(a.start+1)//a.workers;words=allwords[lo:hi]
    active=np.ones(len(words),dtype=bool);cover=OrderCover(words);known=set()
    for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz'):
        with gzip.open(ROOT/name,'rt') as f:known.update(json.loads(line)['word'] for line in f)
    controls=OrderCover(sorted(known));done=attempted=certificates=covered=failures=0
    if path.exists():
        for line in path.read_text().splitlines():
            row=json.loads(line)
            if row['type']=='checkpoint':done=max(done,row['done'])
            elif row['type']=='certificate':
                edges=module.core(row['word'],row['certificate']);active &= ~cover.mask(edges);certificates+=1
    for old in out.glob(f'linear_{a.model}_*.jsonl'):
        if old==path or not old.with_suffix('.stats.json').exists():continue
        for line in old.read_text().splitlines():
            row=json.loads(line)
            if row['type']=='certificate':active &= ~cover.mask(module.core(row['word'],row['certificate']))
    solver=module.solver(a.seconds);started=time.monotonic()
    with open(path,'a') as stream:
        for i in range(done,min(len(words),done+a.limit)):
            w=words[i]
            if not active[i]:covered+=1
            else:
                cert,status=solver.solve(w);attempted+=1
                if status not in(0,2):
                    failures+=1;stream.write(json.dumps({'type':'numerical_failure','word':w,'status':status},separators=(',',':'))+'\n')
                if cert:
                    edges=module.core(w,cert)
                    if np.any(controls.mask(edges)):raise ValueError('New exact core conflicts with a realization')
                    active &= ~cover.mask(edges);certificates+=1
                    stream.write(json.dumps({'type':'certificate','word':w,'certificate':cert,'edges':edges},separators=(',',':'))+'\n')
            done=i+1
            stats={'model':a.model,'start':a.start,'workers':a.workers,'done':done,'total':len(words),'input_pairs':len(allwords),
                   'attempted_this_run':attempted,'certificates':certificates,'covered_or_prior':covered,'numerical_failures':failures,'seconds':round(time.monotonic()-started,2)}
            if done%100==0 or done==len(words):
                stream.write(json.dumps(dict(type='checkpoint',**stats),separators=(',',':'))+'\n');stream.flush()
                path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
        path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
