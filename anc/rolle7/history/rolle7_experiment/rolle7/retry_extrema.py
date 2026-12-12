"""Alternate primal LP for still-relevant numerical failures, same exact cones."""
import argparse,json,time
from pathlib import Path
from . import extremal_envelope as e,first_extremum as f,paired_extrema as p,polynomial_cone as pc
MODULES={'envelope':e,'extremum':f,'paired':p}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=4);a=ap.parse_args();out=Path(__file__).resolve().parents[1]/'results/stage7'
 targets=json.loads((out/'retry_targets.json').read_text())[a.start::a.workers];path=out/f'retry_extrema_{a.start}_{a.workers}.jsonl';old=set()
 if path.exists():old={(r['family'],json.dumps(r['key'])) for r in map(json.loads,path.read_text().splitlines())}
 with path.open('a') as h:
  for target in targets:
   tag=(target['family'],json.dumps(target['key']))
   if tag in old:continue
   module=MODULES[target['family']];key=target['key'];B,_=module.constraints(key[0],tuple(key[1]));t=time.monotonic();cert,status=pc.solve_primal([],B,module.NV,target['degree'],3)
   if cert:module.verify(key,cert)
   row={**target,'type':'certificate' if cert else 'unresolved','status':status,'seconds':time.monotonic()-t}
   if cert:row['certificate']=cert
   h.write(json.dumps(row,separators=(',',':'))+'\n');h.flush();old.add(tag)
 rows=list(map(json.loads,path.read_text().splitlines()));stats={'done':len(rows),'total':len(targets),'certificates':sum(r['type']=='certificate' for r in rows),'numerical_failures':sum(r['status'] not in(0,2) for r in rows),'seconds':sum(r['seconds'] for r in rows)}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
