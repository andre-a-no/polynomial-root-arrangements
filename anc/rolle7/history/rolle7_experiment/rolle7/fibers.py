"""Enumerate constant-term chambers for selected, fixed sextic derivatives.

Candidate thresholds use floating point; every accepted degree-seven word
has a complete integer sign-change certificate. This is not an exclusion.
"""
import gzip,json,time
from pathlib import Path
import numpy as np
from .search import propose,certify_nodes,reflected
from .witnesses import from_integer_roots,verify_witness

ROOT=Path(__file__).resolve().parents[1]

def main():
    t=time.monotonic();seeds=[];seen=set();new=failed=0
    # The completed first random run is a fixed, reproducible seed collection.
    with gzip.open(ROOT/'results/witnesses_17112026.jsonl.gz','rt') as f:
        for line in f:
            row=json.loads(line);seen.add(row['word']);seeds.append(row['certificate']['roots'])
    outpath=ROOT/'results/witnesses_fibers.jsonl.gz'
    with gzip.open(outpath,'wt',compresslevel=5) as out:
        for idx,roots in enumerate(seeds):
            prop=propose(roots)
            if prop is None:continue
            word,roots,xs=prop
            mid=(roots[0]+roots[-1])/2;scale=(roots[-1]-roots[0])/2
            rr=(np.array(roots,dtype=float)-mid)/scale
            c=np.poly(rr);coeff=from_integer_roots(roots)
            nodes=[((x-mid)/scale,int(j)) for x,j in zip(xs,word) if j!='0']
            critical=sorted(x for x,j in nodes if j==1)
            def val(x):return float(np.prod(x-rr))
            L=max(-val(x) for x in critical[::2])
            U=min(-val(x) for x in critical[1::2])
            if not L<U:continue
            levels=sorted({L,U}|{-val(x) for x,j in nodes if j>1 and L<-val(x)<U})
            for lo,hi in zip(levels,levels[1:]):
                delta=(lo+hi)/2;shift=int(round(delta*scale**7))
                shifted=coeff.copy();shifted[-1]+=shift
                cc=c.copy();cc[-1]+=shift/scale**7
                r=np.roots(cc)
                if np.max(np.abs(r.imag))>1e-9:continue
                merged=sorted(nodes+[(float(x.real),0) for x in r])
                w=''.join(str(j) for x,j in merged)
                if w>w[::-1]:
                    w=w[::-1];xx=np.array([-x for x,j in merged[::-1]])*scale-mid
                    shifted=[((-1)**i)*a for i,a in enumerate(shifted)]
                else:xx=np.array([x for x,j in merged])*scale+mid
                if w in seen:continue
                cert=certify_nodes(w,{'coefficients':shifted},xx)
                if cert is None:failed+=1;continue
                verify_witness(w[::-1],reflected(cert),7)
                seen.add(w);new+=1;out.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
            if (idx+1)%5000==0:print('fibers',idx+1,'new_pairs',new,'seconds',round(time.monotonic()-t,1),flush=True)
    stats={'seed_fibers':len(seeds),'new_pairs':new,'failed_proposals':failed,'seconds':round(time.monotonic()-t,2)}
    outpath.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
