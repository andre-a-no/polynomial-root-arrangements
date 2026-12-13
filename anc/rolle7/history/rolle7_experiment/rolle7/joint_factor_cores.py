"""Search joint-factor identities and propagate their exact order cores."""
import argparse,gzip,json,time
from pathlib import Path
import numpy as np
from .joint_factors import Solver
from .deletion_trace import joint_core
from .quadratic_cores import encode_positions,covered_mask,universal_order

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--seed',type=int,required=True);ap.add_argument('--attempts',type=int,default=3000);a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];out=root/'results/stage3'
    with gzip.open(out/'after_primitive_d6.txt.gz','rt') as f:words=[w.strip() for w in f]
    P=encode_positions(words);active=np.ones(len(words),dtype=bool);reach=universal_order()
    with gzip.open(root/'results/certificates_n7.jsonl.gz','rt') as f:PW=encode_positions([json.loads(x)['word'] for x in f])
    previous=out/'joint_factor_cores.json'
    if previous.exists():
        for row in json.loads(previous.read_text()):active &= ~covered_mask(P,row['edges'],reach)
    # Sorted random batches retain some locality for the simplex basis.
    rng=np.random.default_rng(a.seed);permutation=rng.permutation(len(words));solver=Solver();t=time.monotonic();attempted=cores=failed=0
    path=out/f'joint_cores_{a.seed}.jsonl';initial=active.copy()
    with open(path,'w') as f:
        for start in range(0,len(permutation),100):
            for idx in sorted(permutation[start:start+100]):
                if not active[idx]:continue
                word=words[idx];cert,status=solver.solve(word);attempted+=1
                if status not in(0,2):failed+=1
                if cert:
                    edges=joint_core(word,cert)
                    if np.any(covered_mask(PW,edges,reach)):raise ValueError('Joint-factor core hits a certified realization')
                    mask=covered_mask(P,edges,reach);new=int(np.sum(active & mask));active &= ~mask;cores+=1
                    f.write(json.dumps({'word':word,'certificate':cert,'edges':edges,'new_pairs_in_worker':new},separators=(',',':'))+'\n');f.flush()
                stats={'attempts':attempted,'cores':cores,'new_pairs_in_worker':int(np.sum(initial & ~active)),'numerical_failures':failed,'seconds':round(time.monotonic()-t,2)}
                if attempted%100==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
                if attempted>=a.attempts:break
            if attempted>=a.attempts:break
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
