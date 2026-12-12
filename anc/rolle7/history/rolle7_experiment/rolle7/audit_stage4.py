"""Independent exact replay and disjoint accounting for the stage-four additions."""
import gzip,json,time
from collections import Counter
from pathlib import Path
import numpy as np
from .audit_stage3 import Coverage
from . import primitive,marker_primitive,joint_metric,polar_mean,anchor_model,anchor_cover,anchor_boundary_cover,quadratic
ROOT=Path(__file__).resolve().parents[1]

def read(path):
    with path.open() as f:
        for j,line in enumerate(f):
            try:yield j,json.loads(line)
            except json.JSONDecodeError:raise ValueError(f'Incomplete record {path}:{j}')

def main():
    from .stage4_inventory import verify as verify_inputs
    input_inventory=verify_inputs()
    started=time.monotonic();out=ROOT/'results/stage4';base=json.loads((ROOT/'results/stage3/summary.json').read_text())
    with gzip.open(ROOT/'results/stage3/unresolved_canonical.txt.gz','rt') as f:words=[w.strip() for w in f]
    realized=[]
    for path in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz'):
        with gzip.open(ROOT/path,'rt') as f:realized.extend(json.loads(line)['word'] for line in f)
    realized=sorted(set(realized));coverage=Coverage(words,realized);packed=np.packbits(np.zeros(len(words),dtype=bool));ledger=['']*len(words);counts=Counter();checked=Counter()
    def add(mask,rule,kind):
        nonlocal packed
        new=mask & ~packed;ids=np.flatnonzero(np.unpackbits(new)[:len(words)])
        for i in ids:ledger[int(i)]=rule
        counts[kind]+=len(ids);packed|=mask
    bad={};known={primitive.signature(w) for w in realized}|{primitive.signature(w[::-1]) for w in realized}
    for p in sorted(out.glob('positive_primitive*.jsonl')):
        for j,r in read(p):
            if r['type']!='certificate':continue
            key=tuple(r['key']);primitive.verify(*key,r['certificate']);checked['primitive']+=1
            for k in (key,(key[0][::-1],-key[1])):
                if k in known:raise ValueError('Primitive obstruction hits a realization')
                bad[k]=p.name+':'+str(j)
    mask=np.array([primitive.signature(w) in bad for w in words]);add(np.packbits(mask),'primitive_class','higher_primitive')
    for i in np.flatnonzero(mask):ledger[int(i)]=bad[primitive.signature(words[i])]
    print('Higher primitive:',2*int(mask.sum()),flush=True)
    markerbad={};knownmarkers={}
    for p in sorted(out.glob('positive_marker*.jsonl')):
        for j,r in read(p):
            if r['type']!='certificate':continue
            key=tuple(r['key']);marker_primitive.verify(key,r['certificate']);checked['marker']+=1;der=key[2];pair=len(key)==6;group=(der,pair)
            if group not in knownmarkers:knownmarkers[group]={k for w in realized for ww in (w,w[::-1]) for k in marker_primitive.signatures(ww,der,pair)}
            for k in (key,marker_primitive.reflected_key(key)):
                if k in knownmarkers[group]:raise ValueError('Marker obstruction hits realization')
                markerbad[k]=p.name+':'+str(j)
    for der,pair in knownmarkers:
        hits=[next((markerbad[k] for k in marker_primitive.signatures(w,der,pair) if k in markerbad),'') for w in words]
        for rule in sorted(set(hits)-{''}):add(np.packbits(np.array([r==rule for r in hits])),rule,'higher_marker')
    for family,module in (('metric',joint_metric),('polar',polar_mean)):
        for p in sorted(out.glob('linear_'+family+'_*.jsonl')):
            for j,r in read(p):
                if r['type']!='certificate':continue
                edges=module.core(r['word'],r['certificate']);checked[family]+=1
                if [list(e) for e in edges]!=r['edges']:raise ValueError('Core trace mismatch')
                if np.any(coverage.mask(edges,True)):raise ValueError('Core hits realization')
                add(coverage.mask(edges),p.name+':'+str(j),family)
        print(family,2*int(np.unpackbits(packed)[:len(words)].sum()),flush=True)
    for p in sorted(out.glob('quadratic_retry*.jsonl')):
        for j,r in read(p):
            if r['type']!='certificate':continue
            edges=quadratic.verify(r['word'],r['certificate'],7);checked['quadratic_retry']+=1
            if np.any(coverage.mask(edges,True)):raise ValueError('Quadratic core hits realization')
            add(coverage.mask(edges),p.name+':'+str(j),'quadratic_retry')
    anchorbad={};knownanchor={anchor_model.signature(w) for w in realized}|{anchor_model.signature(w[::-1]) for w in realized}
    for p in sorted(out.glob('anchor_full_v3_*.jsonl'))+sorted(out.glob('anchor_boundary_full_v2_*.jsonl')):
        for j,r in read(p):
            if r['type']!='certificate':continue
            key=(r['key'][0],tuple(r['key'][1]));checked['anchor_trees']+=1;checker=anchor_boundary_cover if p.name.startswith('anchor_boundary') else anchor_cover;checked['anchor_leaves']+=checker.verify_tree(key,r['tree'])['leaves']
            for k in (key,anchor_model.reflected(key)):
                if k in knownanchor:raise ValueError('Anchor obstruction hits realization')
                anchorbad[k]=p.name+':'+str(j)
    hits=[anchorbad.get(anchor_model.signature(w),'') for w in words]
    for rule in sorted(set(hits)-{''}):add(np.packbits(np.array([r==rule for r in hits])),rule,'anchor_cover')
    excluded=np.unpackbits(packed)[:len(words)].astype(bool);lower=2*len(realized);upper=base['upper_bound_conditional_on_degree6_completeness']-2*int(excluded.sum())
    summary={'degree':7,'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'newly_excluded_words':2*int(excluded.sum()),
        'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':upper-lower,'new_exclusions_by_stage_words':{k:2*v for k,v in counts.items()},
        'certificates_checked':dict(checked),'upper_lower_ratio':upper/lower,'complete_classification':upper==lower,'upper_bound_assumption':base['upper_bound_assumption'],
        'audit_seconds':round(time.monotonic()-started,2),'verified_signature_inputs':input_inventory,'full_passes':{},'finite_search_results':[]}
    for family,n in (('metric',8),('polar',4)):
        stats=[json.loads(p.read_text()) for p in out.glob(f'linear_{family}_full_*_{n}.stats.json')]
        summary['full_passes'][family]={'complete':len(stats)==n and all(s['done']==s['total'] for s in stats) and sum(s['total'] for s in stats)==len(words),
            'done':sum(s['done'] for s in stats),'total':len(words),'numerical_failures':sum(s['numerical_failures'] for s in stats)}
    anchor_expected={(k[0],tuple(k[1])) for k in json.loads((out/'quartic_anchor_keys.json').read_text())}
    for family in ('anchor_full_v3','anchor_boundary_full_v2'):
        found=[]
        for p in out.glob(family+'_*.jsonl'):
            for j,r in read(p):found.append((r['key'][0],tuple(r['key'][1])))
        stats=[json.loads(p.read_text()) for p in out.glob(family+'_*.stats.json')]
        if len(found)!=len(set(found)) or not set(found)<=anchor_expected:raise ValueError('Duplicate or foreign anchor key')
        summary['full_passes'][family]={'complete':len(stats)==3 and set(found)==anchor_expected and all(r['done']==r['total'] for r in stats),'done':len(found),'total':len(anchor_expected),'complete_exclusion_trees':sum(r['certificates'] for r in stats)}
    p=out/'linear_metric_retry_0_1.stats.json'
    if p.exists():summary['metric_retry']=json.loads(p.read_text())
    for p in sorted(out.glob('positive_*.stats.json')):summary['finite_search_results'].append(dict(file=p.name,**json.loads(p.read_text())))
    for p in sorted(out.glob('anchor_full_v3_*.stats.json'))+sorted(out.glob('anchor_boundary_full_v2_*.stats.json')):summary['finite_search_results'].append(dict(file=p.name,**json.loads(p.read_text())))
    summary['quadratic_retries']=[dict(file=p.name,**json.loads(p.read_text())) for p in sorted(out.glob('quadratic_retry*.stats.json'))]
    statuses={}
    for p in sorted(out.glob('quadratic_retry*.jsonl')):
        for j,r in read(p):statuses[r['word']]=r['type']
    summary['quadratic_retry_final_status_counts']=dict(Counter(statuses.values()))
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with gzip.open(out/'unresolved_canonical.txt.gz','wt',compresslevel=9) as f:
        for i,w in enumerate(words):
            if not excluded[i]:f.write(w+'\n')
    with gzip.open(out/'exclusion_ledger.tsv.gz','wt',compresslevel=9) as f:
        f.write('canonical_word\texact_certificate_file_and_zero_based_line\n')
        for i,w in enumerate(words):
            if excluded[i]:f.write(w+'\t'+ledger[i]+'\n')
    from .words import derivative_word
    tails=Counter(derivative_word(w) for w in realized)+Counter(derivative_word(w[::-1]) for w in realized)
    unknown=Counter()
    for i,w in enumerate(words):
        if not excluded[i]:unknown.update((derivative_word(w),derivative_word(w[::-1])))
    sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()))
    summary['derivative_tail_classification']={'extends':sum(bool(tails[w]) for w in sextics),'does_not_extend':sum(not tails[w] and not unknown[w] for w in sextics),'unresolved':sum(not tails[w] and bool(unknown[w]) for w in sextics)}
    with (out/'derivative_tail_counts.tsv').open('w') as f:
        f.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
        for w in sextics:f.write(f'{w}\t{tails[w]}\t{unknown[w]}\t'+('extends' if tails[w] else 'unresolved' if unknown[w] else 'does_not_extend')+'\n')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    np.save(out/'verified_excluded_mask.npy',excluded)
    print(json.dumps({k:v for k,v in summary.items() if k!='finite_search_results'},indent=2),flush=True)
if __name__=='__main__':main()
