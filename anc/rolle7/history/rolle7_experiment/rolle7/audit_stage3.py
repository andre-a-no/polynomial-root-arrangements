"""Exact audit and non-overlapping accounting of all third-stage certificates."""
import gzip,json,time
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from .primitive import verify as verify_primitive,signature as primitive_signature
from .marker_primitive import verify as verify_marker,signatures as marker_signatures,reflected_key
from .hermite_boxes import verify as verify_hermite,signature as hermite_signature,reflect as hermite_reflect
from .deletion_trace import joint_core
from .quadratic_exact_fast import verify as verify_quadratic
from .quadratic_cores import encode_positions,universal_order,reflection_nodes
from .witnesses import verify_witness
from .search import reflected
from .words import derivative_word
from .factor_sign_audit import verify_saved as verify_factor_signs

ROOT=Path(__file__).resolve().parents[1]

def read_rows(path):
    if path.suffix=='.gz':
        with gzip.open(path,'rt') as f:
            for line in f:yield json.loads(line)
    else:
        # A live search may be appending. Only complete snapshot lines count.
        data=path.read_bytes();lines=data[:data.rfind(b'\n')+1].splitlines()
        for line in lines:
            if line:yield json.loads(line)

def verify_marker_file(path):
    result=[]
    for j,r in enumerate(read_rows(path)):
        key=tuple(r['key']);verify_marker(key,r['certificate']);result.append((j,key))
    return result

def verify_quadratic_file(path):
    result=[];failures=[]
    for j,r in enumerate(read_rows(path)):
        if r['type']=='numerical_failure':failures.append(r['word'])
        if r['type']!='certificate':continue
        edges=verify_quadratic(r['word'],r['certificate'])
        if [list(e) for e in edges]!=r['edges']:raise ValueError('Quadratic trace differs')
        result.append((j,edges))
    return result,failures

def verify_suffix_manifest(out,stats):
    if 'parallel_suffix_manifest' not in stats:return
    manifest=json.loads((out/stats['parallel_suffix_manifest']).read_text())
    if not manifest['merged'] or manifest['outer_total']!=stats['total'] or manifest['outer_shard']!=stats['start']:
        raise ValueError('Invalid parallel-suffix completion')
    ranges=manifest['suffix_ranges'];position=manifest['completed_prefix'];parts=len(ranges)
    for part,(first,last) in enumerate(ranges):
        if first!=position or last<first:raise ValueError('Parallel suffix ranges overlap or leave a gap')
        p=out/f"quadratic_suffix_{stats['start']}_{stats['workers']}_{part}_{parts}.stats.json"
        child=json.loads(p.read_text())
        if child['first_in_outer_shard']!=first or child['done']!=last-first or child['total']!=last-first:
            raise ValueError('Incomplete parallel suffix range')
        position=last
    if position!=stats['total'] or position-manifest['completed_prefix']!=manifest['suffix_pairs']:
        raise ValueError('Parallel suffix does not cover the outer shard')

class Coverage:
    def __init__(self,words,realized):
        self.P=encode_positions(words);self.W=encode_positions(realized);self.reach=universal_order();self.ref=reflection_nodes();self.masks={};self.known={}
    def mask(self,edges,known=False):
        P=self.W if known else self.P;cache=self.known if known else self.masks
        out=np.full((len(P)+7)//8,255,dtype=np.uint8);mir=out.copy()
        for a,b in edges:
            if self.reach[a][b]:continue
            for u,v,target in ((a,b,out),(self.ref[b],self.ref[a],mir)):
                if (u,v) not in cache:cache[u,v]=np.packbits(P[:,u]<P[:,v])
                target &= cache[u,v]
        result=out|mir
        if len(P)%8:result[-1] &= 255<<(8-len(P)%8)&255
        return result

def main():
    t=time.monotonic();out=ROOT/'results/stage3';baseline=json.loads((ROOT/'results/stage2/summary.json').read_text())
    with gzip.open(ROOT/'results/stage2/unresolved_canonical.txt.gz','rt') as f:words=[w.strip() for w in f]
    with gzip.open(ROOT/'results/certificates_n7.jsonl.gz','rt') as f:realized=[json.loads(x)['word'] for x in f]
    original_realized=set(realized);new_realizations={}
    for p in sorted(out.glob('neighbor_witnesses_*.jsonl.gz')):
        if not p.with_suffix('.stats.json').exists():continue
        for r in read_rows(p):
            w=r['word']
            if w in original_realized or w in new_realizations:continue
            if w>=w[::-1]:raise ValueError('Noncanonical new realization')
            verify_witness(w,r['certificate'],7);verify_witness(w[::-1],reflected(r['certificate']),7)
            new_realizations[w]=r['certificate'];realized.append(w)
    print('Exact new realization pairs:',len(new_realizations),flush=True)
    index={w:i for i,w in enumerate(words)};ledger=['']*len(words);excluded=np.zeros(len(words),dtype=bool);counts=Counter();checked=Counter()
    keys=[primitive_signature(w) for w in words];known_keys={primitive_signature(w) for w in realized}|{primitive_signature(w[::-1]) for w in realized}
    def add_mask(mask,rule,stage):
        new=mask & ~excluded;counts[stage]+=int(new.sum())
        for i in np.flatnonzero(new):ledger[int(i)]=rule
        excluded[:] |= mask
    bad={};initial_quartic_quintic_bad=set()
    for p in sorted(out.glob('primitive_d*_p*_*_*.jsonl.gz')):
        if not p.with_suffix('.stats.json').exists():continue
        for j,r in enumerate(read_rows(p)):
            verify_primitive(r['tail'],r['sign'],r['certificate']);checked['primitive']+=1
            stage='primitive_products' if '_p1_' in p.name else 'primitive'
            for key in ((r['tail'],r['sign']),(r['tail'][::-1],-r['sign'])):
                if key in known_keys:raise ValueError('Primitive certificate hits a realization')
                bad.setdefault(key,(p.name+':'+str(j),stage))
                if p.name.startswith('primitive_d5_p0_'):initial_quartic_quintic_bad.add(key)
    for i,key in enumerate(keys):
        if key in bad:rule,stage=bad[key];excluded[i]=True;ledger[i]=rule;counts[stage]+=1
    print('Exact primitive exclusions:',2*int(excluded.sum()),'words',flush=True)
    markerbad={};known_markers={}
    markerfiles=[p for p in sorted(out.glob('marker_j*_d*_*_*.jsonl.gz')) if p.with_suffix('.stats.json').exists()]
    with ProcessPoolExecutor(max_workers=8) as pool:
        for p,rows in zip(markerfiles,pool.map(verify_marker_file,markerfiles)):
            for j,key in rows:
                checked['moving_marker']+=1
                der=key[2];paired=len(key)==6;group=(der,paired);mirror=reflected_key(key)
                if group not in known_markers:
                    known_markers[group]={k for w in realized for k in marker_signatures(w,der,paired)}|{k for w in realized for k in marker_signatures(w[::-1],der,paired)}
                if key in known_markers[group] or mirror in known_markers[group]:raise ValueError('Moving marker hits a realization')
                markerbad.setdefault(key,p.name+':'+str(j));markerbad.setdefault(mirror,p.name+':'+str(j))
    ders={(k[2],len(k)==6) for k in markerbad}
    for i,w in enumerate(words):
        if excluded[i]:continue
        hit=next((markerbad[k] for der,paired in ders for k in marker_signatures(w,der,paired) if k in markerbad),None)
        if hit:excluded[i]=True;ledger[i]=hit;counts['moving_marker']+=1
    print('After moving-marker identities:',2*int(excluded.sum()),'words',flush=True)
    hb={};known_h={hermite_signature(w) for w in realized}|{hermite_signature(w[::-1]) for w in realized}
    for p in sorted(out.glob('hermite_h4_depth*_*.jsonl')):
        for j,r in enumerate(read_rows(p)):
            sig=tuple(r['signature']);leaves=verify_hermite(sig,r['tree']);checked['hermite_trees']+=1;checked['hermite_leaves']+=leaves
            if sig in known_h or hermite_reflect(sig) in known_h:raise ValueError('Hermite pattern hits a realization')
            hb.setdefault(sig,p.name+':'+str(j));hb.setdefault(hermite_reflect(sig),p.name+':'+str(j))
    for i,w in enumerate(words):
        if excluded[i]:continue
        sig=hermite_signature(w)
        if sig in hb:excluded[i]=True;ledger[i]=hb[sig];counts['hermite']+=1
    print('After Hermite interval covers:',2*int(excluded.sum()),'words',flush=True)
    rejected,factor_sign_stats=verify_factor_signs(realized)
    if not rejected <= set(index):raise ValueError('Factor-sign word outside the original residual set')
    checked['factor_sign_rejections']=len(rejected)
    for i,w in enumerate(words):
        if not excluded[i] and w in rejected:
            excluded[i]=True;ledger[i]='factor_signs_exact.cpp:integer_replay';counts['factor_signs']+=1
    print('After exact factor-sign replay:',2*int(excluded.sum()),'words',flush=True)
    coverage=Coverage(words,realized);packed=np.packbits(excluded)
    def add_core(edges,rule,stage):
        nonlocal packed
        if np.any(coverage.mask(edges,True)):raise ValueError('Order core hits a certified realization')
        mask=coverage.mask(edges);new=mask & ~packed
        if np.any(new):
            ids=np.flatnonzero(np.unpackbits(new)[:len(words)]);counts[stage]+=len(ids)
            for i in ids:ledger[int(i)]=rule
        packed |= mask
    p=out/'joint_factor_cores.json'
    jointfiles=[(p,json.loads(p.read_text()))] if p.exists() else []
    jointfiles += [(p,read_rows(p)) for p in sorted(out.glob('joint_cores_*.jsonl'))]
    for p,rows in jointfiles:
        for j,r in enumerate(rows):
            edges=joint_core(r['word'],r['certificate']);checked['joint_factors']+=1
            if [list(e) for e in edges]!=r['edges']:raise ValueError('Joint trace differs')
            add_core(edges,p.name+':'+str(j),'joint_factors')
    print('After joint-factor cores:',2*int(np.unpackbits(packed)[:len(words)].sum()),'words',flush=True)
    numerical_failures=set()
    quadraticfiles=sorted(out.glob('full_quadratic_*_8.jsonl'))
    with ProcessPoolExecutor(max_workers=8) as pool:
        for p,(rows,failures) in zip(quadraticfiles,pool.map(verify_quadratic_file,quadraticfiles)):
            numerical_failures.update(failures)
            for j,edges in rows:
                checked['quadratic']+=1;add_core(edges,p.name+':'+str(j),'quadratic')
            print('Checked quadratic shard',p.name,'total excluded words',2*int(np.unpackbits(packed)[:len(words)].sum()),flush=True)
    excluded=np.unpackbits(packed)[:len(words)].astype(bool);total=int(excluded.sum());lower=2*len(realized);upper=baseline['upper_bound_conditional_on_degree6_completeness']-2*total
    for w in new_realizations:
        if w not in index or excluded[index[w]]:raise ValueError('New realization conflicts with classification')
    remaining_numerical_failures={w for w in numerical_failures if not excluded[index[w]] and w not in new_realizations}
    factor_input=set((out/'factor_sign_full_input.txt').read_text().splitlines())
    if any(not excluded[i] and w not in new_realizations and w not in factor_input for i,w in enumerate(words)):
        raise ValueError('A final unresolved word was missed by the factor-sign pass')
    stats=[]
    for p in sorted(out.glob('full_quadratic_*_8.stats.json')):
        stat=json.loads(p.read_text());verify_suffix_manifest(out,stat);stats.append(stat)
    complete=len(stats)==8 and all(s['done']==s['total'] for s in stats) and sum(s['total'] for s in stats)==492668
    progress=[json.loads(p.read_text()) for p in out.glob('full_quadratic_*_8.progress.json')]
    summary={'degree':7,'previous_upper_bound':baseline['upper_bound_conditional_on_degree6_completeness'],
             'certified_realizations':lower,'newly_excluded_words':2*total,'upper_bound_conditional_on_degree6_completeness':upper,
             'unresolved_words':upper-lower,'new_exclusions_by_stage_words':{k:2*v for k,v in counts.items()},'certificates_checked':dict(checked),
             'new_certified_realizations':2*len(new_realizations),
             'factor_sign_pass':factor_sign_stats,
             'quadratic_numerical_failure_words_still_unresolved':2*len(remaining_numerical_failures),
             'full_quadratic_pass':complete,'quadratic_words_processed_or_previously_excluded':2*sum(s['done'] for s in progress),
             'upper_lower_ratio':upper/lower,'complete_classification':upper==lower,'audit_seconds':round(time.monotonic()-t,2),
             'upper_bound_assumption':baseline['upper_bound_assumption']}
    tail_realized=Counter(derivative_word(w) for w in realized)+Counter(derivative_word(w[::-1]) for w in realized)
    tail_unresolved=Counter()
    for i,w in enumerate(words):
        if not excluded[i] and w not in new_realizations:
            tail_unresolved[derivative_word(w)]+=1;tail_unresolved[derivative_word(w[::-1])]+=1
    sextic_words=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()))
    if sum(tail_realized.values())!=lower or sum(tail_unresolved.values())!=upper-lower:raise ValueError('Tail accounting mismatch')
    with open(out/'derivative_tail_counts.tsv','w') as f:
        f.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
        for w in sextic_words:
            status='extends' if tail_realized[w] else ('unresolved' if tail_unresolved[w] else 'does_not_extend')
            f.write(f'{w}\t{tail_realized[w]}\t{tail_unresolved[w]}\t{status}\n')
    summary['derivative_tail_classification']={'extends':sum(bool(tail_realized[w]) for w in sextic_words),
        'does_not_extend':sum(not tail_realized[w] and not tail_unresolved[w] for w in sextic_words),
        'unresolved':sum(not tail_realized[w] and bool(tail_unresolved[w]) for w in sextic_words)}
    with gzip.open(out/'unresolved_canonical.txt.gz','wt',compresslevel=9) as f:
        for i,w in enumerate(words):
            if not excluded[i] and w not in new_realizations:f.write(w+'\n')
    with gzip.open(out/'certificates_n7_new.jsonl.gz','wt',compresslevel=9) as f:
        for w,cert in sorted(new_realizations.items()):f.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
    with gzip.open(out/'new_exclusion_ledger.tsv.gz','wt',compresslevel=9) as f:
        f.write('canonical_word\tcertificate_reference\n')
        for i,w in enumerate(words):
            if excluded[i]:f.write(w+'\t'+ledger[i]+'\n')
    with gzip.open(out/'after_primitive_d5.txt.gz','rt') as f:scanwords=[w.strip() for w in f]
    expected_scan=[w for w,key in zip(words,keys) if key not in initial_quartic_quintic_bad]
    if scanwords!=expected_scan:raise ValueError('Frozen quadratic input differs from exact primitive-D5 filtering')
    # Every true bit is backed by the exact audit above. Searches can skip it.
    mask=np.array([excluded[index[w]] for w in scanwords],dtype=bool)
    temporary=out/'verified_scan_exclusions.tmp.npy';np.save(temporary,mask);temporary.replace(out/'verified_scan_exclusions.npy')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
