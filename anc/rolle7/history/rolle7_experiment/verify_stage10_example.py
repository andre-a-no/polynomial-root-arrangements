"""Check one concrete new exclusion without running any numerical solver."""
import json,gzip
from pathlib import Path
from rolle7 import jet_hermite as h, all_marker_pairs as m
ROOT=Path(__file__).resolve().parent

def main():
 example=json.loads((ROOT/'results/stage10/example_exclusion.json').read_text())
 word=example['word'];key=m.freeze(example['key'])
 assert example['reflection']==word[::-1] and word<word[::-1]
 with gzip.open(ROOT/'results/stage9/unresolved_canonical.txt.gz','rt') as f:
  assert any(line.strip()==word for line in f),'Word is not in the inherited residual'
 assert key in set(m.signatures_independent(word))
 assert key in set(m.signatures_independent(word[::-1]))
 h.verify('two',key,example['certificate'])
 print(json.dumps({'word':word,'reflection':word[::-1],'exact_identity_verified':True,'certificate_degree':example['certificate']['degree'],'terms':len(example['certificate']['terms'])}))
if __name__=='__main__':main()
