"""Check one concrete exclusion without running a numerical solver."""
import json,gzip
from pathlib import Path
from rolle7 import multinode as m,extrema_marker as one,extrema_two_markers as two,all_marker_pairs as ap
ROOT=Path(__file__).resolve().parent
def main():
 example=json.loads((ROOT/'results/stage11/example_exclusion.json').read_text())
 word=example['word'];mode=example['mode'];key=(one if mode=='one' else two).freeze(example['key'])
 assert example['reflection']==word[::-1] and word<word[::-1]
 with gzip.open(ROOT/'results/stage10/unresolved_canonical.txt.gz','rt') as f:
  assert any(line.strip()==word for line in f),'Word is not in the inherited residual'
 def signatures(word):
  return (one.canon(k) for k in one.signatures(word)) if mode=='one' else ap.signatures_independent(word,pairs=ap.PAIRS)
 assert key in set(signatures(word))
 assert key in set(signatures(word[::-1]))
 m.verify(mode,key,example['certificate'])
 print(json.dumps({'word':word,'reflection':word[::-1],'model':mode,'exact_identity_verified':True,'certificate_degree':example['certificate']['degree'],'terms':len(example['certificate']['terms'])}))
if __name__=='__main__':main()
