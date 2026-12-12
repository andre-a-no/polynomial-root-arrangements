import argparse,json,time,warnings
from pathlib import Path
from . import extremum_cover as e
def main():
 warnings.filterwarnings('ignore',message='Unrecognized options detected')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=4);ap.add_argument('--degree',type=int,default=10);ap.add_argument('--depth',type=int,default=2);a=ap.parse_args()
 out=Path(__file__).resolve().parents[1]/'results/stage7';keys=json.loads((out/'extremum_cover_keys.json').read_text())[a.start::a.workers];path=out/f'extremum_cover_d{a.degree}_{a.start}_{a.workers}.jsonl'
 old={json.dumps(r['key']) for r in map(json.loads,path.read_text().splitlines())} if path.exists() else set()
 with path.open('a') as f:
  for key in keys:
   if json.dumps(key) in old:continue
   t=time.monotonic();tree,stats=e.search(key,a.degree,1,a.depth);row={'key':key,'type':'certificate' if tree else 'unresolved','seconds':time.monotonic()-t,'statistics':stats}
   if tree:row['certificate']=tree
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush();old.add(json.dumps(key))
   if len(old)%10==0:print({'done':len(old),'total':len(keys)},flush=True)
 rows=list(map(json.loads,path.read_text().splitlines()));stats={'done':len(rows),'total':len(keys),'certificates':sum(r['type']=='certificate' for r in rows),'numerical_failures':sum(r['statistics']['numerical_failures'] for r in rows),'seconds':sum(r['seconds'] for r in rows),'degree':a.degree,'depth':a.depth}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
