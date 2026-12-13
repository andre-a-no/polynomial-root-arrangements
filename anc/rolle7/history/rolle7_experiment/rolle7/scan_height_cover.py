import argparse,json
from pathlib import Path
from .height_cover import search
ROOT=Path(__file__).resolve().parents[1]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=2);a=ap.parse_args();out=ROOT/'results/stage6'
 targets=json.loads((out/'height_cover_targets.json').read_text())[a.start::a.workers];path=out/f'height_cover_{a.start}_{a.workers}.jsonl'
 with path.open('w') as f:
  for w in targets:
   tree,stats=search(w);row={'word':w,'type':'certificate' if tree else 'unresolved','statistics':stats}
   if tree:row['certificate']=tree
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush();print(stats,flush=True)
if __name__=='__main__':main()
