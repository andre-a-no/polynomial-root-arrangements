"""Generalize exact quadratic exclusions to partial-order cores.

A checked polynomial identity is universal in the labeled root coordinates.
Only gaps used in its positive products must keep their orientation. Hence
the same identity excludes every word extending those oriented comparisons.
"""
import argparse,gzip,json,time,warnings
from pathlib import Path
import numpy as np
from .quadratic import Solver,model,ordering,verify

ROOT=Path(__file__).resolve().parents[1]

def universal_order():
    nodes,*_=model();reach=[[False]*28 for _ in range(28)]
    for j in range(6):
        for k,y in enumerate(nodes[j+1]):reach[nodes[j][k]][y]=True;reach[y][nodes[j][k+1]]=True
    for k in range(28):
        for i in range(28):
            for j in range(28):reach[i][j]|=reach[i][k] and reach[k][j]
    return reach

def reflection_nodes():
    return [v for group in model()[0] for v in group[::-1]]

def encode_positions(words):
    A=np.frombuffer(''.join(words).encode('ascii'),dtype=np.uint8).reshape(-1,28)
    P=np.empty(A.shape,dtype=np.uint8);offset=0
    for j in range(7):
        m=7-j;rows,cols=np.nonzero(A==ord(str(j)))
        if len(rows)!=len(words)*m:raise ValueError('Invalid multiplicities')
        P[rows,np.tile(np.arange(m),len(words))+offset]=cols;offset+=m
    return P

def covered_mask(positions,edges,reach=None):
    reach=reach or universal_order();ref=reflection_nodes()
    mask=np.ones(len(positions),dtype=bool);mirror=mask.copy()
    for a,b in edges:
        if reach[a][b]:continue
        mask &= positions[:,a]<positions[:,b]
        mirror &= positions[:,ref[b]]<positions[:,ref[a]]
    return mask|mirror

def main():
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--seed',type=int,default=17);ap.add_argument('--attempts',type=int,default=500)
    ap.add_argument('--round',type=int,default=1);ap.add_argument('--ignore-known-exclusions',action='store_true');a=ap.parse_args()
    directory=ROOT/'results/stage2'
    with gzip.open(ROOT/'results/unresolved_canonical.txt.gz','rt') as f:words=[x.strip() for x in f]
    position_path=directory/'unresolved_positions.npy'
    if position_path.exists():P=np.load(position_path)
    else:P=encode_positions(words);np.save(position_path,P)
    active=np.ones(len(words),dtype=bool)
    excluded_path=directory/'excluded_before_cores.npy'
    if excluded_path.exists() and not a.ignore_known_exclusions:active &= ~np.load(excluded_path)
    initial_active=active.copy();rng=np.random.default_rng(a.seed);permutation=rng.permutation(len(words))
    reach=universal_order();solver=Solver();attempts=cores=failed=lp_calls=0;t=time.monotonic()
    path=directory/f'quadratic_cores_r{a.round}_{a.seed}.jsonl.gz'
    with gzip.open(path,'wt',compresslevel=6) as out:
        for idx in permutation:
            if not active[idx]:continue
            w=words[idx];result,status=solver.solve(w);attempts+=1;lp_calls+=1
            if status==99:failed+=1
            if result:
                order=ordering(w);allowed=set(range(27))
                conditional=[i for i in range(27) if not reach[order[i]][order[i+1]]]
                rng.shuffle(conditional)
                for gap in conditional:
                    reduced,code=solver.solve(w,allowed-{gap});lp_calls+=1
                    if reduced:allowed.remove(gap);result=reduced
                edges=verify(w,result['certificate']);mask=covered_mask(P,edges,reach)
                if not mask[idx]:raise ValueError('Core failed to cover its seed')
                newly=int(np.sum(mask & active));active &= ~mask;cores+=1
                row={'word':w,'certificate':result['certificate'],'edges':edges,'covered_initial_pairs':int(np.sum(mask & initial_active)),'new_pairs_in_worker':newly}
                out.write(json.dumps(row,separators=(',',':'))+'\n')
            if attempts%50==0:
                stats={'attempts':attempts,'cores':cores,'covered_pairs':int(np.sum(initial_active & ~active)),'unreconstructed':failed,'lp_calls':lp_calls,'seconds':round(time.monotonic()-t,2),'seed':a.seed,'round':a.round}
                path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
            if attempts>=a.attempts:break
    stats={'attempts':attempts,'cores':cores,'covered_pairs':int(np.sum(initial_active & ~active)),'unreconstructed':failed,'lp_calls':lp_calls,'seconds':round(time.monotonic()-t,2),'seed':a.seed,'round':a.round}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
