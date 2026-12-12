"""Higher-degree exact identities on the frozen surviving signature lists."""
import argparse,json,time
from pathlib import Path
from . import primitive,marker_primitive,positive_gap_fast

ROOT=Path(__file__).resolve().parents[1]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,required=True);ap.add_argument('--marker',type=int,default=0)
    ap.add_argument('--products',action='store_true');ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--backend',choices=('dual','primal'),default='dual');ap.add_argument('--tag',default='');ap.add_argument('--seconds',type=float,default=10)
    ap.add_argument('--limit',type=int,default=1000000);a=ap.parse_args();out=ROOT/'results/stage4'
    kind=f'marker{a.marker}' if a.marker else 'primitive';keys_name=f'marker_keys_j{a.marker}.json' if a.marker else 'primitive_keys.json'
    keys=[tuple(k) for k in json.loads((out/keys_name).read_text())];selected=keys[a.start::a.workers]
    path=out/f'positive_{kind}_d{a.degree}_p{int(a.products)}_{a.start}_{a.workers}{a.tag}.jsonl';previous=set()
    for old in out.glob(f'positive_{kind}_*.jsonl'):
        if old==path or not old.with_suffix('.stats.json').exists():continue
        for line in old.read_text().splitlines():
            row=json.loads(line)
            if row['type']=='certificate':previous.add(tuple(row['key']))
    started=time.monotonic();certificates=failures=skips=0
    with open(path,'w') as stream:
        for i,key in enumerate(selected[:a.limit]):
            if key in previous:cert=None;status=2;skips+=1
            elif a.marker:cert,status=marker_primitive.solve(key,a.degree)
            else:cert,status=getattr(positive_gap_fast,'solve_primal' if a.backend=='primal' else 'solve')(key[0],key[1],a.degree,a.products,a.seconds)
            if cert:
                if a.marker:marker_primitive.verify(key,cert)
                else:primitive.verify(key[0],key[1],cert)
                certificates+=1;stream.write(json.dumps({'type':'certificate','key':list(key),'certificate':cert},separators=(',',':'))+'\n');stream.flush()
            if status not in (0,2):failures+=1;stream.write(json.dumps({'type':'numerical_failure','key':list(key),'status':status},separators=(',',':'))+'\n')
            stats={'kind':kind,'degree':a.degree,'products':a.products,'start':a.start,'workers':a.workers,'done':i+1,'total':len(selected),
                   'all_keys':len(keys),'certificates':certificates,'numerical_failures':failures,'prior_exclusions':skips,'seconds':round(time.monotonic()-started,2)}
            if (i+1)%20==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
        path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
