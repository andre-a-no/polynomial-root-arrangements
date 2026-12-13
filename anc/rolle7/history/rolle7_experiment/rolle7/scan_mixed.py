import argparse,json,time,warnings
from pathlib import Path
from . import mixed_markers as m
ROOT=Path(__file__).resolve().parents[1]
def main():
 warnings.filterwarnings('ignore',message='Unrecognized options detected')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=3);ap.add_argument('--degree',type=int,default=5);ap.add_argument('--seconds',type=float,default=2);ap.add_argument('--priority',action='store_true');ap.add_argument('--limit',type=int,default=100000);ap.add_argument('--tag');ap.add_argument('--primal',action='store_true');a=ap.parse_args();out=ROOT/'results/stage6'
 keys=json.loads((out/('mixed_priority_keys.json' if a.priority else 'mixed_keys.json')).read_text());selected=keys[a.start::a.workers][:a.limit];tag=a.tag or ('priority' if a.priority else 'full');path=out/f'mixed_d{a.degree}_{tag}_{a.start}_{a.workers}.jsonl';old={tuple(json.loads(line)['key']) for line in path.read_text().splitlines()} if path.exists() else set()
 with path.open('a') as f:
  for key in selected:
   if tuple(key) in old:continue
   t=time.monotonic();cert,status=m.solve(key,a.degree,a.seconds,primal=a.primal);row={'key':key,'type':'certificate' if cert else 'unresolved','status':status,'seconds':time.monotonic()-t}
   if cert:m.verify(key,cert);row['certificate']=cert
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush();old.add(tuple(key))
   if len(old)%50==0:print({'done':len(old),'total':len(selected)},flush=True)
 rows=[json.loads(line) for line in path.read_text().splitlines()];stats={'degree':a.degree,'done':len(rows),'total':len(selected),'all_keys':len(keys),'certificates':sum(r['type']=='certificate' for r in rows),'numerical_failures':sum(r['status'] not in(0,2) for r in rows),'seconds_budget':a.seconds,'seconds':sum(r['seconds'] for r in rows)}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
