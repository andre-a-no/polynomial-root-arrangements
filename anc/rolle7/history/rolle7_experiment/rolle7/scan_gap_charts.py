"""Finite full-key attempt at exact ternary root-gap covers."""
import argparse,json,time,warnings
from pathlib import Path
from . import gap_charts
ROOT=Path(__file__).resolve().parents[1]

def main():
 warnings.filterwarnings('ignore',message='Unrecognized options detected')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=3);ap.add_argument('--depth',type=int,default=2);a=ap.parse_args()
 if a.depth not in(2,3):raise ValueError('Supported complete chart depths are 2 and 3')
 out=ROOT/'results/stage5';keys=json.loads((out/'primitive_keys.json').read_text());selected=keys[a.start::a.workers];tag='full' if a.depth==2 else 'depth3';path=out/f'gapcharts_d6_{tag}_{a.start}_{a.workers}.jsonl'
 old={tuple(json.loads(line)['key']) for line in path.read_text().splitlines()} if path.exists() else set()
 with path.open('a') as f:
  for key in selected:
   if tuple(key) in old:continue
   t=time.monotonic();tree,stats=gap_charts.search(key,degree=6,seconds=1,max_depth=a.depth)
   row={'key':key,'type':'certificate' if tree else 'unresolved','seconds':time.monotonic()-t,'statistics':stats}
   if tree:row['certificate']=tree
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush()
 rows=[json.loads(line) for line in path.read_text().splitlines()]
 summary={'family':'gapcharts','degree':6,'done':len(rows),'total':len(selected),'all_keys':len(keys),'certificates':sum(r['type']=='certificate' for r in rows),'unclosed':sum(r['type']!='certificate' for r in rows),'nodes':sum(r['statistics']['nodes'] for r in rows),'numerical_failures':sum(r['statistics']['numerical_failures'] for r in rows),'seconds_budget':1,'max_depth':a.depth}
 path.with_suffix('.stats.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary,flush=True)

if __name__=='__main__':main()
