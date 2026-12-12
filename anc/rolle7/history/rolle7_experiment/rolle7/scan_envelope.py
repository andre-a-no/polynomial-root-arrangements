import argparse,json,time,warnings
from pathlib import Path
from . import extremal_envelope as e
def main():
 warnings.filterwarnings('ignore',message='Unrecognized options detected')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=1);ap.add_argument('--degree',type=int,default=12);ap.add_argument('--seconds',type=float,default=2);ap.add_argument('--extremum',action='store_true');ap.add_argument('--paired',action='store_true');a=ap.parse_args()
 global e
 if a.extremum:from . import first_extremum as e
 if a.paired:from . import paired_extrema as e
 out=Path(__file__).resolve().parents[1]/'results/stage7';keys=json.loads((out/'envelope_keys.json').read_text())[a.start::a.workers]
 prefix='extremum' if a.extremum else 'envelope'
 if a.paired:prefix='paired'
 path=out/f'{prefix}_d{a.degree}_{a.start}_{a.workers}.jsonl';old={json.dumps(r['key']) for r in map(json.loads,path.read_text().splitlines())} if path.exists() else set()
 with path.open('a') as f:
  for key in keys:
   if json.dumps(key) in old:continue
   t=time.monotonic();cert,status=e.solve(key,a.degree,a.seconds)
   if cert:e.verify(key,cert)
   B,names=e.constraints(key[0],tuple(key[1]));row={'key':key,'type':'certificate' if cert else 'unresolved','status':status,'seconds':time.monotonic()-t,'conditions':len(B)}
   if cert:row['certificate']=cert
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush();old.add(json.dumps(key))
   if len(old)%25==0:print({'done':len(old),'total':len(keys),'last':row['type']},flush=True)
 rows=list(map(json.loads,path.read_text().splitlines()));stats={'done':len(rows),'total':len(keys),'certificates':sum(r['type']=='certificate' for r in rows),'numerical_failures':sum(r['status'] not in(0,2) for r in rows),'seconds':sum(r['seconds'] for r in rows),'degree':a.degree}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
