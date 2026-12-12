"""Immutable stage-twelve inputs and stage-thirteen record conventions."""
from .stage12_common import ROOT,freeze,geometry,signatures
import json,gzip
from pathlib import Path
OUT=ROOT/'results/stage13'
TAIL='012031042315204103210'
def residual():
 with gzip.open(ROOT/'results/stage12/unresolved_canonical.txt.gz','rt') as f:return [l.strip() for l in f]
def known_records():
 from .stage12_common import known_records as previous
 out=previous()
 with gzip.open(ROOT/'results/stage12/certificates_n7_new.jsonl.gz','rt') as f:
  for l in f:r=json.loads(l);out[r['word']]=r['certificate']
 return out
def new_sources():
 p=ROOT/'results/stage12'
 for path in sorted(list(p.glob('pairs_[0-5].jsonl'))+list(p.glob('confluent_*_d4_*.jsonl'))):
  for i,line in enumerate(path.read_text().splitlines()):
   r=json.loads(line)
   if r['type']=='certificate':yield str(path.relative_to(ROOT))+':'+str(i),r,('confluent' if path.name.startswith('confluent') else 'multinode')
def read_reference(ref):
 name,line=ref.rsplit(':',1);return json.loads((ROOT/name).read_text().splitlines()[int(line)])
