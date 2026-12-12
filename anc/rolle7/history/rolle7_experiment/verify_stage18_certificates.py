"""Portable exact replay of the stage18 increment, without search libraries."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,gzip,hashlib,time
from verify_stage18_tree import verify
from rolle7.primitive import signature
from rolle7.words import validate_word
ROOT=Path(__file__).resolve().parent
def key(w):
 t,s=signature(w);return min((t,s),(t[::-1],-s))
def check(item):
 raw=(ROOT/item['file']).read_bytes();assert hashlib.sha256(raw).hexdigest()==item['sha256'];r=json.loads(raw)
 assert all(r[k]==item[k] for k in ('index','tail','mean_sign','positive_marker','negative_marker'));result=verify(r,require_complete=True)
 return item['index'],r,result
def main():
 start=time.monotonic()
 for line in (ROOT/'SHA256SUMS').read_text().splitlines():
  digest,name=line.split('  ',1);assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
 out=ROOT/'results/stage18';summary=json.loads((out/'summary.json').read_text());index=json.loads((out/'certificate_index.json').read_text())
 with ProcessPoolExecutor(max_workers=8) as pool:checked=list(pool.map(check,index['certificates']))
 records={i:r for i,r,c in checked};assert len(records)==len(checked)==summary['complete_condition_certificates'];ledger=[json.loads(l) for l in (out/'exclusion_ledger.jsonl').read_text().splitlines()]
 with gzip.open(ROOT/'results/stage17/unresolved_canonical.txt.gz','rt') as f:previous={line.strip() for line in f}
 words=set();members={i:set() for i in records}
 for row in ledger:
  w=row['word'];validate_word(w,7);validate_word(w[::-1],7);assert w<w[::-1] and w in previous and w not in words;words.add(w)
  r=records[row['certificate_index']];assert row['file']==next(item['file'] for item in index['certificates'] if item['index']==r['index']);assert key(w)==(r['tail'],r['mean_sign'])
  v=w if signature(w)==key(w) else w[::-1];z=[(-1)**v[i+1:].count('0') for i,ch in enumerate(v) if ch!='0'];assert z[r['positive_marker']]==1 and z[r['negative_marker']]==-1;members[r['index']].add(w)
 for i,r in records.items():assert members[i]==set(r['covered_words'])
 assert 2*len(words)==summary['newly_excluded_words']==index['oriented_exclusions']
 assert 2*len(previous-words)==summary['unresolved_words'] and summary['new_realizations']==0
 assert summary['previous_upper_bound']-2*len(words)==summary['upper_bound_conditional_on_degree6_completeness']
 assert summary['previous_lower_bound']==summary['certified_realizations']
 leaves=sum(sum(c['counts'].values()) for i,r,c in checked)
 print('VERIFIED',len(records),'complete certificates,',leaves,'closed leaves,',len(words)*2,'excluded oriented words;',round(time.monotonic()-start,3),'seconds')
if __name__=='__main__':main()
