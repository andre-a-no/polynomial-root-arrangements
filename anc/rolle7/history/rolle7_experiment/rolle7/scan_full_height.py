import argparse,json,time,warnings
from pathlib import Path
from .full_height import optimize,certify_shape
ROOT=Path(__file__).resolve().parents[1]

def main():
 warnings.filterwarnings('ignore',message='Values in x were outside bounds')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=4);ap.add_argument('--limit',type=int,default=100000);a=ap.parse_args();out=ROOT/'results/stage6'
 targets=json.loads((out/'height_targets.json').read_text())[a.start::a.workers][:a.limit]
 path=out/f'height_{a.start}_{a.workers}.jsonl';old={json.loads(line)['target'] for line in path.read_text().splitlines()} if path.exists() else set()
 with path.open('a') as f:
  for row in targets:
   w=row['word']
   if w in old:continue
   started=time.monotonic();attempts=[];witness=None
   for seed in row['seeds']:
    try:
     roots,stats=optimize(w,seed);attempts.append(stats)
     if stats['scaled_margin']>1e-9:
      witness=certify_shape(w,roots)
      if witness:break
    except (ValueError,FloatingPointError,OverflowError) as e:attempts.append({'numerical_error':str(e)})
   rec={'target':w,'type':'witness' if witness else 'unresolved','attempts':attempts,'seconds':time.monotonic()-started}
   if witness:rec.update(witness)
   f.write(json.dumps(rec,separators=(',',':'))+'\n');f.flush()
   old.add(w)
   if len(old)%25==0:print({'done':len(old),'total':len(targets)},flush=True)
 records=[json.loads(line) for line in path.read_text().splitlines()]
 stats={'done':len(records),'total':len(targets),'witness_records':sum(r['type']=='witness' for r in records),'seconds':sum(r['seconds'] for r in records)}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
