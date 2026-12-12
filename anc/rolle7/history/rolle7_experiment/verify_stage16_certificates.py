"""Portable verifier for the complete stage16 certificates and word ledger."""
from pathlib import Path
from collections import Counter
import json,hashlib,gzip,time
from verify_stage16_tree import verify
from rolle7.primitive import signature
from rolle7.words import validate_word
from rolle7.witnesses import verify_witness
ROOT=Path(__file__).resolve().parent
def signed_key(word):
 t,s=signature(word);return min((t,s),(t[::-1],-s))
def main():
 start=time.monotonic();out=ROOT/'results/stage16';index=json.loads((out/'certificate_index.json').read_text());sources={};leaves=0
 for item in index['certificates']:
  path=ROOT/item['file'];assert hashlib.sha256(path.read_bytes()).hexdigest()==item['sha256'];r=json.loads(path.read_text())
  counts,remaining=verify(r,complete=True);assert not remaining and sum(counts.values())==r['verified_counts']['closed'];leaves+=sum(counts.values())
  assert r['full_family_exclusion'] and r['verified_counts']['open']==r['verified_counts']['boundary']==0
  sources[item['file']]=(r['tail'],r['mean_sign']);print('verified',item['file'],sum(counts.values()),flush=True)
 words=set()
 for line in (out/'exclusion_ledger.jsonl').read_text().splitlines():
  row=json.loads(line);w=row['canonical_word'];validate_word(w,7);assert w<w[::-1] and w not in words;words.add(w)
  assert signed_key(w)==(row['tail'],row['mean_sign'])==sources[row['certificate_file']]
 assert 2*len(words)==index['excluded_oriented_words']
 realized=set()
 with gzip.open(out/'certificates_n7_new.jsonl.gz','rt') as f:
  for line in f:
   r=json.loads(line);w=r['word'];verify_witness(w,r['certificate'],7);assert w not in words;realized.add(w)
 assert 2*len(realized)==index['new_realized_oriented_words']
 print(json.dumps({'complete_certificates':len(sources),'closed_leaves':leaves,'excluded_oriented_words':2*len(words),'new_realized_oriented_words':2*len(realized),'seconds':round(time.monotonic()-start,3)}),flush=True)
if __name__=='__main__':main()
