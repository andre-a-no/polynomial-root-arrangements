"""Rebuild the frozen signature inputs from the complete stage-three residual."""
import gzip,json
from pathlib import Path
from . import primitive,marker_primitive,anchor_model
ROOT=Path(__file__).resolve().parents[1]

def canonical(k,reflect):return min(k,reflect(k))
def verify():
    out=ROOT/'results/stage4'
    with gzip.open(ROOT/'results/stage3/unresolved_canonical.txt.gz','rt') as f:words=[w.strip() for w in f]
    known=[]
    for path in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz'):
        with gzip.open(ROOT/path,'rt') as f:known.extend(json.loads(line)['word'] for line in f)
    stats={}
    def check(name,keys,convert=tuple):
        supplied=[convert(k) for k in json.loads((out/name).read_text())]
        if len(supplied)!=len(set(supplied)) or set(supplied)!=keys:raise ValueError('Frozen signature coverage mismatch: '+name)
        stats[name]=len(keys)
    f=lambda w:canonical(primitive.signature(w),lambda k:(k[0][::-1],-k[1]))
    check('primitive_keys.json',{f(w) for w in words}-{f(w) for w in known})
    for j in range(1,5):
        def group(ww):return {canonical(k,marker_primitive.reflected_key) for w in ww for k in marker_primitive.signatures(w,j)}
        check(f'marker_keys_j{j}.json',group(words)-group(known))
    f=lambda w:canonical(anchor_model.signature(w),anchor_model.reflected)
    check('quartic_anchor_keys.json',{f(w) for w in words}-{f(w) for w in known},lambda k:(k[0],tuple(k[1])))
    return stats
if __name__=='__main__':print(json.dumps(verify(),indent=2))
