import argparse,json,time,warnings
from pathlib import Path
from . import extrema_marker as m,polynomial_cone as pc
def main():
 warnings.filterwarnings('ignore',message='Unrecognized options detected')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);a=ap.parse_args();out=Path(__file__).resolve().parents[1]/'results/stage8';targets=json.loads((out/'retry_marker_targets.json').read_text())[a.start::2];path=out/f'retry_marker_{a.start}_2.jsonl';old={m.freeze(r['key']) for r in map(json.loads,path.read_text().splitlines())} if path.exists() else set()
 with path.open('a') as h:
  for target in targets:
   key=target['key']
   if m.freeze(key) in old:continue
   t=time.monotonic();cert,status=pc.solve(*m.constraints(key),m.NV,6,2,scales=target['scales'])
   if cert:m.verify(key,cert)
   r={**target,'type':'certificate' if cert else 'unresolved','status':status,'seconds':time.monotonic()-t}
   if cert:r['certificate']=cert
   h.write(json.dumps(r,separators=(',',':'))+'\n');h.flush()
 rows=list(map(json.loads,path.read_text().splitlines()));stats={'done':len(rows),'total':len(targets),'certificates':sum(r['type']=='certificate' for r in rows),'numerical_failures':sum(r['status'] not in(0,2) for r in rows)}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
