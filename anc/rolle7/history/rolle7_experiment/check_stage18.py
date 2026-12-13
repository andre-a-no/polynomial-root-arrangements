"""Replay completed trees, caching only by file and verifier fingerprints."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import json,hashlib,time,argparse
from verify_stage18_tree import verify
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/stage18'
FILES=['verify_stage18_tree.py','verify_stage16_tree.py','verify_stage15_independent.py','verify_stage17_heights.py','rolle7/primitive.py']
def check(path,fingerprint):
 raw=path.read_bytes();digest=hashlib.sha256(raw).hexdigest();cache=OUT/'proof_checks'/f'{digest}_{fingerprint}.json'
 if cache.exists():return json.loads(cache.read_text())
 r=json.loads(raw);start=time.monotonic();result=verify(r)
 if r.get('previous_file'):
  source=(ROOT/r['previous_file']).read_bytes();assert hashlib.sha256(source).hexdigest()==r['source_sha256'];old=json.loads(source)
  assert old['grid']==r['grid'] and all(old[k]==r[k] for k in ('tail','mean_sign','positive_marker','negative_marker'))
  def retained(a,b):
   if a.get('kind')=='open':return
   if 'kind' in a:assert a==b;return
   assert a['axis']==b['axis'];retained(a['left'],b['left']);retained(a['right'],b['right'])
  retained(old['tree'],r['tree'])
 row={'file':str(path.relative_to(ROOT)),'sha256':digest,'verifier_fingerprint':fingerprint,**result,'seconds':time.monotonic()-start};cache.write_text(json.dumps(row,indent=2)+'\n');return row
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);args=ap.parse_args();(OUT/'proof_checks').mkdir(exist_ok=True)
 fingerprint=hashlib.sha256(b''.join((ROOT/f).read_bytes() for f in FILES+['check_stage18.py'])).hexdigest();paths=sorted((OUT/'covers').glob('*.json'))+sorted((OUT/'critical').glob('*.json'));start=time.monotonic();rows=[]
 with ProcessPoolExecutor(max_workers=args.workers) as pool:
  fs=[pool.submit(check,p,fingerprint) for p in paths]
  for f in as_completed(fs):
   r=f.result();rows.append(r);print('checked',r['file'],r['complete'],round(r['seconds'],2),flush=True)
 result={'verifier_fingerprint':fingerprint,'files':sorted(rows,key=lambda r:r['file']),'elapsed_seconds':time.monotonic()-start};(OUT/'independent_check.json').write_text(json.dumps(result,indent=2)+'\n');print('VERIFIED',len(rows),'trees',sum(r['complete'] for r in rows),'complete',result['elapsed_seconds'],flush=True)
if __name__=='__main__':main()
