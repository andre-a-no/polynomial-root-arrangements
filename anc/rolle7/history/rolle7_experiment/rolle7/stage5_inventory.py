"""Reconstruct full stage-five key inventories from the preceding residual.

This reads no numerical search results and does not change the frozen lists.
The targeted cubic and inflection samples are explicitly not full inventories.
"""
import gzip,json
from collections import defaultdict
from pathlib import Path
from . import primitive,cubic_remainders as cr,tower_remainders as tr
ROOT=Path(__file__).resolve().parents[1]

def main():
    out=ROOT/'results/stage5'
    with gzip.open(ROOT/'results/stage4/unresolved_canonical.txt.gz','rt') as f:
        words=[line.strip() for line in f]
    known=set()
    for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz'):
        with gzip.open(ROOT/name,'rt') as f:known.update(json.loads(line)['word'] for line in f)
    checks={}
    def check(name,expected):
        saved=[tuple(k) for k in json.loads((out/name).read_text())]
        if len(saved)!=len(set(saved)) or set(saved)!=expected:
            raise ValueError(f'Inventory mismatch: {name}; missing={len(expected-set(saved))}, extra={len(set(saved)-expected)}')
        checks[name]=len(expected)
    for name,module,reflect in (
        ('primitive_keys.json',primitive,lambda k:(k[0][::-1],-k[1])),
        ('cubic_keys.json',cr,cr.reflected)):
        def key(w):
            k=module.signature(w);return min(k,reflect(k))
        check(name,{key(w) for w in words}-{key(w) for w in known})
    def towerkey(w):
        k=tr.signature(w);return min(k,tr.reflected(k))
    controls=defaultdict(set)
    for w in known:
        k=towerkey(w);controls[k[:2]].add(k)
    keys={towerkey(w) for w in words}
    keys={k for k in keys if not any(tr.implies(c,k) for c in controls[k[:2]])}
    check('tower_keys.json',keys)
    result={'previous_residual_pairs':len(words),'certified_realization_pairs':len(known),
            'independently_reconstructed':checks,'targeted_searches_are_full_inventories':False}
    (out/'input_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
