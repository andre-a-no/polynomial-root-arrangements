import json,gzip
from pathlib import Path
from . import extrema_marker as one,extrema_two_markers as two,all_marker_pairs as ap
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/stage12'
def known_records():
 out={}
 for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz','results/stage6/certificates_n7_new.jsonl.gz'):
  with gzip.open(ROOT/name,'rt') as f:
   for line in f:
    r=json.loads(line);out[r['word']]=r['certificate']
 return out
def residual():
 with gzip.open(ROOT/'results/stage11/unresolved_canonical.txt.gz','rt') as f:return [l.strip() for l in f]
def signatures(mode,w):return (one.canon(k) for k in one.signatures(w)) if mode=='one' else ap.signatures(w,pairs=ap.PAIRS)
def freeze(mode,key):return (one if mode=='one' else two).freeze(key)
def geometry(mode,key):return (key[4],0) if mode=='one' else (tuple(v[2] for v in key[2]),key[3])
def old_rows():
 for plan in json.loads((ROOT/'results/stage11/search_configuration.json').read_text()):
  for worker in range(plan['workers']):
   p=ROOT/'results/stage11'/f"{plan['prefix']}_{worker}.jsonl"
   for i,line in enumerate(p.read_text().splitlines()):yield str(p.relative_to(ROOT))+':'+str(i),json.loads(line)
