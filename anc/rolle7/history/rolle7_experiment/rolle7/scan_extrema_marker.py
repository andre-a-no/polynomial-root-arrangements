import argparse,json,time,warnings
from pathlib import Path
from . import extrema_marker as m
def main():
 warnings.filterwarnings('ignore',message='Unrecognized options detected')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=6);ap.add_argument('--degree',type=int,default=6);ap.add_argument('--seconds',type=float,default=1);ap.add_argument('--limit',type=int,default=1000000);ap.add_argument('--primal',action='store_true');ap.add_argument('--tag',default='full');ap.add_argument('--two',action='store_true');a=ap.parse_args()
 global m
 if a.two:from . import extrema_two_markers as m
 prefix='two_marker' if a.two else 'marker'
 out=Path(__file__).resolve().parents[1]/'results/stage8';keys=json.loads((out/(prefix+'_keys.json')).read_text())[a.start::a.workers][:a.limit];path=out/f'{prefix}_{a.tag}_d{a.degree}_{a.start}_{a.workers}.jsonl'
 old={m.freeze(r['key']) for r in map(json.loads,path.read_text().splitlines())} if path.exists() else set()
 with path.open('a') as h:
  for key in keys:
   if m.freeze(key) in old:continue
   t=time.monotonic();cert,status=m.solve(key,a.degree,a.seconds,a.primal)
   if cert:m.verify(key,cert)
   row={'key':key,'type':'certificate' if cert else 'unresolved','status':status,'seconds':time.monotonic()-t}
   if cert:row['certificate']=cert
   h.write(json.dumps(row,separators=(',',':'))+'\n');h.flush();old.add(m.freeze(key))
   if len(old)%50==0:print({'done':len(old),'total':len(keys)},flush=True)
 rows=list(map(json.loads,path.read_text().splitlines()));stats={'done':len(rows),'total':len(keys),'certificates':sum(r['type']=='certificate' for r in rows),'numerical_failures':sum(r['status'] not in(0,2) for r in rows),'seconds':sum(r['seconds'] for r in rows),'degree':a.degree,'lp_seconds':a.seconds,'primal':a.primal}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
