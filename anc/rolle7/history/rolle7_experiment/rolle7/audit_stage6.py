"""Replay all new certificates; count their union against checkpoint five."""
import csv,gzip,json,time
from pathlib import Path
from collections import Counter
from . import mixed_markers as mixed,height_cover
from .witnesses import verify_witness
from .search import reflected
from .words import derivative_word
ROOT=Path(__file__).resolve().parents[1]

def rows(path):
    with path.open() as f:
        for i,line in enumerate(f):yield i,json.loads(line)

def main():
    started=time.monotonic();out=ROOT/'results/stage6';base=json.loads((ROOT/'results/stage5/summary.json').read_text())
    with gzip.open(ROOT/'results/stage5/unresolved_canonical.txt.gz','rt') as f:words=[w.strip() for w in f]
    remaining=set(words);known=set()
    for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz'):
        with gzip.open(ROOT/name,'rt') as f:known.update(json.loads(line)['word'] for line in f)
    assert len(words)==len(remaining) and 2*len(words)==base['unresolved_words']
    assert 2*len(known)==base['certified_realizations']
    new={};witness_records=0
    def accept(r):
        nonlocal witness_records
        w=r['word'];cert=r['certificate'];verify_witness(w,cert,7);verify_witness(w[::-1],reflected(cert),7)
        if w>=w[::-1] or w not in known|remaining:raise ValueError('Witness contradicts old checkpoint or is not canonical')
        witness_records+=1
        if w not in known:new[w]={'word':w,'certificate':cert}
    for p in sorted(out.glob('height_[0-9]*.jsonl')):
        for i,r in rows(p):
            if r['type']=='witness':accept(r)
    for p in sorted(out.glob('tail_primitive_[0-9]*.jsonl')):
        for i,r in rows(p):
            for w in r['witnesses']:accept(w)
    controls={k for w in known|set(new) for ww in(w,w[::-1]) for k in mixed.signatures(ww)}
    bad={};checked=Counter();ledger={}
    for p in sorted(out.glob('mixed*.jsonl')):
        for i,r in rows(p):
            if r['type']!='certificate':continue
            k=tuple(r['key']);mixed.verify(k,r['certificate']);checked['mixed_marker_records']+=1
            for key in(k,mixed.reflected(k)):
                if key in controls:raise ValueError('Mixed certificate hits a verified witness')
                bad[key]=p.name+':'+str(i)
    counts=Counter()
    for w in words:
        rule=next((bad[k] for k in mixed.signatures(w) if k in bad),None)
        if rule:ledger[w]=rule;counts['mixed_markers']+=2
    for p in sorted(out.glob('height_cover_[0-9]*.jsonl')):
        for i,r in rows(p):
            if r['type']!='certificate':continue
            w=r['word'];height_cover.verify_tree(w,r['certificate']);checked['height_covers']+=1;w=min(w,w[::-1])
            if w in known|set(new):raise ValueError('Full height cover hits a verified witness')
            if w not in remaining:raise ValueError('Foreign height-cover word')
            if w not in ledger:ledger[w]=p.name+':'+str(i);counts['full_height_cover']+=2
    if set(new)&set(ledger):raise ValueError('Conflicting new decisions')
    unresolved=remaining-set(ledger)-set(new);passes={}
    def coverage(name,files,expected,field,scope):
        actual=[tuple(r[field]) if isinstance(r[field],list) else r[field] for p in files for i,r in rows(p)]
        if len(actual)!=len(set(actual)) or not set(actual)<=expected:raise ValueError('Repeated or foreign search target '+name)
        passes[name]={'done':len(actual),'total':len(expected),'complete':set(actual)==expected,'scope':scope}
    canon=lambda k:min(k,mixed.reflected(k))
    inventory={canon(k) for w in words for k in mixed.signatures(w)}-{canon(k) for w in known for k in mixed.signatures(w)}
    frozen=[tuple(k) for k in json.loads((out/'mixed_keys.json').read_text())]
    if len(frozen)!=len(set(frozen)) or set(frozen)!=inventory:raise ValueError('Mixed inventory differs from full previous residual')
    (out/'mixed_input_verification.json').write_text(json.dumps({'keys':len(inventory),'pair_types':mixed.PAIRS,'independent_reconstruction':True},indent=2)+'\n')
    coverage('mixed_degree5',sorted(out.glob('mixed_d5_full_*_6.jsonl')),{tuple(k) for k in json.loads((out/'mixed_keys.json').read_text())},'key','all remaining keys for five selected central pair types')
    coverage('mixed_degree6',sorted(out.glob('mixed_d6_priority_*_2.jsonl')),{tuple(k) for k in json.loads((out/'mixed_priority_keys.json').read_text())},'key','256 selected mixed classes')
    coverage('mixed_degree5_primal',sorted(out.glob('mixed_d5_priority_primal_*_3.jsonl')),{tuple(k) for k in json.loads((out/'mixed_priority_keys.json').read_text())},'key','256 selected mixed classes, alternate numerical formulation')
    coverage('full_height_search',sorted(out.glob('height_[0-9]_4.jsonl')),{r['word'] for r in json.loads((out/'height_targets.json').read_text())},'target','at most two residual words per derivative-tail pair')
    coverage('full_height_cover',sorted(out.glob('height_cover_[0-9]_2.jsonl')),set(json.loads((out/'height_cover_targets.json').read_text())),'word','32 selected words; a completed attempt is not a complete parameter cover')
    with (ROOT/'results/stage5/derivative_tail_counts.tsv').open() as f:tails={min(r['sextic_word'],r['sextic_word'][::-1]) for r in csv.DictReader(f,delimiter='\t') if r['status']=='unresolved'}
    coverage('primitive_tail_search',sorted(out.glob('tail_primitive_[0-9]_2.jsonl')),tails,'tail','all previously unclassified sextic-tail pairs, finite numerical restarts')
    allknown=known|set(new);tailknown=Counter(derivative_word(w) for w in allknown)+Counter(derivative_word(w[::-1]) for w in allknown);tailunknown=Counter(derivative_word(w) for w in unresolved)+Counter(derivative_word(w[::-1]) for w in unresolved)
    sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tc={'extends':sum(bool(tailknown[w]) for w in sextics),'does_not_extend':sum(not tailknown[w] and not tailunknown[w] for w in sextics),'unresolved':sum(not tailknown[w] and bool(tailunknown[w]) for w in sextics)}
    lower=2*len(allknown);upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger)
    assert upper-lower==2*len(unresolved)
    s={'degree':7,'previous_lower_bound':base['certified_realizations'],'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':2*len(new),'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(unresolved),'upper_lower_ratio':upper/lower,'new_exclusions_by_stage_words':dict(counts),'certificates_checked':dict(checked),'realization_records_checked':witness_records,'full_passes':passes,'complete_classification':upper==lower,'upper_bound_assumption':base['upper_bound_assumption'],'derivative_tail_classification':tc,'audit_seconds':time.monotonic()-started}
    (out/'summary.json').write_text(json.dumps(s,indent=2)+'\n')
    with gzip.open(out/'certificates_n7_new.jsonl.gz','wt') as f:
        for w,r in sorted(new.items()):f.write(json.dumps(r,separators=(',',':'))+'\n')
    with gzip.open(out/'unresolved_canonical.txt.gz','wt') as f:
        for w in sorted(unresolved):f.write(w+'\n')
    with gzip.open(out/'exclusion_ledger.tsv.gz','wt') as f:
        f.write('canonical_word\texact_certificate_file_and_zero_based_line\n')
        for w,rule in sorted(ledger.items()):f.write(w+'\t'+rule+'\n')
    with (out/'derivative_tail_counts.tsv').open('w') as f:
        f.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
        for w in sextics:f.write(f'{w}\t{tailknown[w]}\t{tailunknown[w]}\t'+('extends' if tailknown[w] else 'unresolved' if tailunknown[w] else 'does_not_extend')+'\n')
    print(json.dumps(s,indent=2),flush=True)

if __name__=='__main__':main()
