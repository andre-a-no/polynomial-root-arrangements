"""Portable verifier for the accepted stage17 increment (Python + SymPy)."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,gzip,hashlib,time
from verify_stage17_boundary import verify_record
from verify_stage17_heights import verify_record as verify_height
from rolle7.primitive import signature
from rolle7.words import validate_word
from rolle7.witnesses import verify_witness
ROOT=Path(__file__).resolve().parent
def key(w):
 t,s=signature(w);return min((t,s),(t[::-1],-s))
def main():
 start=time.monotonic()
 for line in (ROOT/'SHA256SUMS').read_text().splitlines():
  checksum,name=line.split('  ',1);assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==checksum,name
 out=ROOT/'results/stage17';data=json.loads((out/'boundary_certificates.json').read_text());summary=json.loads((out/'summary.json').read_text())
 assert len({r['index'] for r in data['records']})==len(data['records'])
 with ProcessPoolExecutor(max_workers=8) as pool:checked=list(pool.map(verify_record,data['records']))
 mapping={r['index']:r for r in data['records']};ledger=[json.loads(l) for l in (out/'exclusion_ledger.jsonl').read_text().splitlines()];words=set();height={}
 with gzip.open(ROOT/'results/stage16/unresolved_canonical.txt.gz','rt') as f:previous=set(l.strip() for l in f)
 for row in ledger:
  w=row['word'];validate_word(w,7);assert w==min(w,w[::-1]) and w not in words and w in previous;words.add(w)
  assert list(key(w))==row['signature']
  if row['kind']=='local_circuit':
   r=mapping[row['certificate_index']];assert key(w)==(r['tail'],r['mean_sign'])
  elif row['kind']=='height_pair':
   name=row['file']
   if name not in height:height[name]=verify_height(ROOT/name);assert height[name]['complete']
   r=json.loads((ROOT/name).read_text());v=w if signature(w)==key(w) else w[::-1];z=[(-1)**v[i+1:].count('0') for i,ch in enumerate(v) if ch!='0']
   assert key(w)==(r['tail'],r['mean_sign']) and z[r['positive_marker']]==1 and z[r['negative_marker']]==-1
  else:raise AssertionError('Unknown certificate type')
 new=set()
 with gzip.open(out/'certificates_n7_new.jsonl.gz','rt') as f:
  for line in f:
   r=json.loads(line);w=r['word'];assert w in previous and w not in words and w not in new;verify_witness(w,r['certificate'],7);new.add(w)
 assert len(words)*2==summary['newly_excluded_words'] and len(new)*2==summary['new_realizations']
 assert len(previous-words-new)*2==summary['unresolved_words']
 assert summary['previous_upper_bound']-2*len(words)==summary['upper_bound_conditional_on_degree6_completeness']
 assert summary['previous_lower_bound']+2*len(new)==summary['certified_realizations']
 print('VERIFIED',len(checked),'local certificates,',sum(r['closed_boxes'] for r in checked),'boundary boxes,',2*len(words),'excluded oriented words;',round(time.monotonic()-start,3),'seconds')
if __name__=='__main__':main()
