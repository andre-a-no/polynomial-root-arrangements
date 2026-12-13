"""Verify stage-two certificates and exact coverage, including reflections.

All identities and comparisons are exact. NumPy accelerates only comparisons
of uint8 node positions and boolean set accounting; no floating point or
optimization is used in this audit.
"""
import gzip,json,time
from pathlib import Path
from collections import Counter
import numpy as np
from .witnesses import read_json,_unique_object
from .audit import read_rows
from .deletion_order import deletion_bounds,Checker
from .deletion_linear import verify as verify_deletion
from .moment_linear import verify as verify_moment
from .quadratic import verify as verify_quadratic
from .quadratic_cores import encode_positions,covered_mask,universal_order

ROOT=Path(__file__).resolve().parents[1]

def main():
    t=time.monotonic();out=ROOT/'results/stage2';baseline=read_json(ROOT/'results/summary.json')
    with gzip.open(ROOT/'results/unresolved_canonical.txt.gz','rt') as f:words=[w.strip() for w in f]
    if len(set(words))!=len(words) or len(words)*2!=baseline['unresolved_words']:raise ValueError('Baseline unresolved set')
    index={w:i for i,w in enumerate(words)};P=encode_positions(words)
    realized=[row['word'] for row in read_rows(ROOT/'results/certificates_n7.jsonl.gz')];PW=encode_positions(realized)
    if len(realized)*2!=baseline['certified_realizations']:raise ValueError('Baseline witnesses')
    reach=universal_order();excluded=np.zeros(len(words),dtype=bool);ledger=['']*len(words);counts=Counter();checker=Checker();core_count=0
    def add_word(w,rule,kind):
        if w not in index:raise ValueError('New exclusion outside unresolved set')
        i=index[w]
        if not excluded[i]:excluded[i]=True;ledger[i]=rule;counts[kind]+=1
    def order_check(row):
        w=row['word'];k=row['root_index']
        if type(k)is not int or not 0<=k<7:raise ValueError('Invalid deletion index')
        bounds=deletion_bounds(w,k)
        if bounds is not None and checker.compatible(bounds):raise ValueError('A sextic type survives')
    processed=0
    for i in range(8):
        path=out/f'deletion_order_{i}_8.json';rows=read_json(path);stat=read_json(path.with_suffix('.stats.json'));processed+=stat['processed']
        if len(rows)!=stat['excluded_pairs']:raise ValueError('Deletion worker count')
        seen=set()
        for j,row in enumerate(rows):
            if row['word'] in seen:raise ValueError('Repeated deletion record')
            seen.add(row['word']);order_check(row);add_word(row['word'],f'{path.name}:{j}','deletion_order')
    if processed!=len(words):raise ValueError('Incomplete combinatorial deletion pass')
    print('Exact root-deletion pairs:',counts['deletion_order'],flush=True)
    for path in sorted(out.glob('moment_*.jsonl.gz')):
        grid=int(path.name.split('_')[1])
        for j,row in enumerate(read_rows(path)):
            verify_moment(row['word'],row['certificate'],grid=grid);add_word(row['word'],f'{path.name}:{j}','moment_linear')
    for path in sorted(out.glob('deletion_*.jsonl.gz')):
        for j,row in enumerate(read_rows(path)):
            if row['kind']=='deletion_order':order_check(row)
            elif row['kind']=='deletion_linear':verify_deletion(row['word'],row['certificate'])
            else:raise ValueError('Unknown deletion rule')
            add_word(row['word'],f'{path.name}:{j}','deletion_linear')
    paths=sorted(out.glob('quadratic_*.jsonl.gz'))
    for path in paths:
        for j,row in enumerate(read_rows(path)):
            edges=verify_quadratic(row['word'],row['certificate']);core_count+=1
            if [list(e) for e in edges]!=row['edges']:raise ValueError('Stored core edges differ')
            if np.any(covered_mask(PW,edges,reach)):raise ValueError('Quadratic core hits a realization')
            mask=covered_mask(P,edges,reach)
            if not mask[index[row['word']]]:raise ValueError('Core does not cover seed')
            new=mask & ~excluded
            for idx in np.flatnonzero(new):ledger[int(idx)]=f'{path.name}:{j}'
            counts['quadratic']+=int(new.sum());excluded|=mask
        print('Audited quadratic file:',path.name,'new total pairs',int(excluded.sum()),flush=True)
    extra=out/'pruned_core_pilot.json'
    if extra.exists():
        row=read_json(extra);edges=verify_quadratic(row['word'],row['certificate']);core_count+=1
        if np.any(covered_mask(PW,edges,reach)):raise ValueError('Pruned core hits a realization')
        mask=covered_mask(P,edges,reach);new=mask & ~excluded
        for idx in np.flatnonzero(new):ledger[int(idx)]=extra.name
        counts['quadratic']+=int(new.sum());excluded|=mask
    total=int(excluded.sum());lower=baseline['certified_realizations'];upper=baseline['upper_bound_conditional_on_degree6_completeness']-2*total
    summary={'degree':7,'previous_upper_bound':baseline['upper_bound_conditional_on_degree6_completeness'],
             'certified_realizations':lower,'newly_excluded_words':2*total,
             'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':upper-lower,
             'new_exclusions_by_stage_words':{k:2*v for k,v in counts.items()},
             'quadratic_certificates_checked':core_count,'upper_lower_ratio':upper/lower,
             'complete_classification':False,'full_combinatorial_deletion_pass':True,
             'full_quadratic_pass':False,'audit_seconds':round(time.monotonic()-t,2),
             'upper_bound_assumption':baseline['upper_bound_assumption']}
    with gzip.open(out/'new_exclusion_ledger.tsv.gz','wt',compresslevel=9) as f:
        f.write('canonical_word\tcertificate_reference\n')
        for w,i in index.items():
            if excluded[i]:f.write(w+'\t'+ledger[i]+'\n')
    with gzip.open(out/'unresolved_canonical.txt.gz','wt',compresslevel=9) as f:
        for w,i in index.items():
            if not excluded[i]:f.write(w+'\n')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
