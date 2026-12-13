"""Rebuild class inventories, verify integer identities, and union exclusions."""
import gzip,json,csv,time
from collections import Counter
from pathlib import Path
from . import extrema_marker as one,extrema_two_markers as two,anchor_model as am
from .words import derivative_word
ROOT=Path(__file__).resolve().parents[1]
def rows(paths):
 for path in paths:
  for i,line in enumerate(path.read_text().splitlines()):yield path,i,json.loads(line)
def coarse(w):
 k=am.signature(w);return min(k,am.reflected(k))
def main():
 started=time.monotonic();out=ROOT/'results/stage8';base=json.loads((ROOT/'results/stage7/summary.json').read_text());known=set()
 for name in('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz','results/stage6/certificates_n7_new.jsonl.gz'):
  with gzip.open(ROOT/name,'rt') as h:known.update(json.loads(line)['word'] for line in h)
 with gzip.open(ROOT/'results/stage7/unresolved_canonical.txt.gz','rt') as h:words=[w.strip() for w in h]
 if len(words)!=len(set(words)) or 2*len(words)!=base['unresolved_words'] or 2*len(known)!=base['certified_realizations']:raise ValueError('Bad source checkpoint')
 coarse_controls={coarse(w) for w in known};ledger={};counts=Counter();byderivative=Counter();checked=Counter();passes={};coverage={}
 for family,module,pattern,keyfile in [('single',one,'marker_full_d6_*_6.jsonl','marker_keys.json'),('joint_pair',two,'two_marker_priority_d6_*_2.jsonl','two_marker_keys.json')]:
  controls={module.canon(k) for w in known for k in module.signatures(w)};inventory=Counter(module.canon(k) for w in words for k in module.signatures(w));unknown=set(inventory)-controls
  expected=unknown if family=='single' else set(sorted(unknown,key=lambda k:(-inventory[k],k))[:256]);frozen=[module.freeze(k) for k in json.loads((out/keyfile).read_text())]
  if len(frozen)!=len(set(frozen)) or set(frozen)!=expected:raise ValueError('Frozen input mismatch '+family)
  bad={};actual=[];failed=0;failed_inflections=set()
  for path,i,r in rows(sorted(out.glob(pattern))):
   k=module.freeze(r['key']);actual.append(k);failed+=r['status'] not in(0,2)
   if family=='single' and k[2]==2 and r['status'] not in(0,2):failed_inflections.add(k)
   if k not in expected:raise ValueError('Foreign target '+family)
   if r['type']=='certificate':
    module.verify(k,r['certificate']);checked[family]+=1
    if k in controls:raise ValueError('Certificate hits an existing realization')
    bad[k]=path.name+':'+str(i)
  if len(actual)!=len(set(actual)):raise ValueError('Repeated pass target')
  passes[family]={'done':len(actual),'total':len(expected),'complete':set(actual)==expected,'scope':'all unknown keys for 14 marker types' if family=='single' else '256 highest-coverage unknown keys for five pair types','numerical_failures':failed}
  if family=='joint_pair':
   other=[];other_failed=0
   for path,i,r in rows(sorted(out.glob('two_marker_priority_primal_d6_*_2.jsonl'))):
    k=module.freeze(r['key']);other.append(k);other_failed+=r['status'] not in(0,2)
    if k not in expected:raise ValueError('Foreign primal pair key')
    if r['type']=='certificate':
     module.verify(k,r['certificate']);checked['joint_pair_primal']+=1
     if k in controls:raise ValueError('Primal pair hits a realization')
     bad[k]=path.name+':'+str(i)
   if len(other)!=len(set(other)):raise ValueError('Repeated primal pair target')
   passes['joint_pair_primal']={'done':len(other),'total':len(expected),'complete':set(other)==expected,'scope':'same 256 selected two-marker keys, alternate numerical LP','numerical_failures':other_failed}
  coverage[family]={'all_classes':len(inventory),'known_realizable_classes':len(set(inventory)&controls),'unknown_classes':len(unknown),'attempted_classes':len(expected)}
  if family=='single':
   single_controls=controls;single_inventory=inventory;single_failed_inflections=failed_inflections
   for path,i,r in rows([out/'calibration.jsonl']+sorted(out.glob('marker_pilot*.jsonl'))):
    if r['type']!='certificate':continue
    k=module.freeze(r['key']);module.verify(k,r['certificate']);checked['calibration']+=1
    if k not in unknown or k in controls:raise ValueError('Invalid calibration key')
    bad[k]=path.name+':'+str(i)
  for w in words:
   hits=[module.canon(k) for k in module.signatures(w) if module.canon(k) in bad]
   if hits and w not in ledger:
    k=hits[0];ledger[w]=bad[k];counts[family]+=2
    if family=='single':byderivative[k[2]]+=2
 # Reconstruct the bounded retry selection from completed inflection statuses.
 expected_retry=set(sorted(single_failed_inflections,key=lambda k:(-single_inventory[k],k))[:128])
 targets=json.loads((out/'retry_marker_targets.json').read_text());frozen_retry=[one.freeze(r['key']) for r in targets]
 if len(frozen_retry)!=len(set(frozen_retry)) or set(frozen_retry)!=expected_retry:raise ValueError('Retry selection mismatch')
 retry_actual=[];retry_bad={};retry_failures=0
 for path,i,r in rows(sorted(out.glob('retry_marker_[01]_2.jsonl'))):
  k=one.freeze(r['key']);retry_actual.append(k);retry_failures+=r['status'] not in(0,2)
  if r['family']!='single' or k not in expected_retry:raise ValueError('Foreign scaled retry')
  if r['type']!='certificate':continue
  one.verify(k,r['certificate']);checked['scaled_retry']+=1
  if k in single_controls:raise ValueError('Retry hits an existing realization')
  retry_bad[k]=path.name+':'+str(i)
 if len(retry_actual)!=len(set(retry_actual)):raise ValueError('Repeated scaled retry target')
 passes['scaled_retry']={'done':len(retry_actual),'total':len(expected_retry),'complete':set(retry_actual)==expected_retry,'scope':'128 highest-coverage failed inflection keys with alternate monomial scaling','numerical_failures':retry_failures}
 for w in words:
  hits=[one.canon(k) for k in one.signatures(w) if one.canon(k) in retry_bad]
  if hits and w not in ledger:ledger[w]=retry_bad[hits[0]];counts['scaled_retry']+=2
 unresolved=set(words)-set(ledger);lower=base['certified_realizations'];upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger)
 assert upper-lower==2*len(unresolved)
 newly_refined=2*sum(coarse(w) in coarse_controls for w in ledger)
 examples={}
 for w in sorted(known):examples.setdefault(coarse(w),w)
 example_word=next((w for w in sorted(ledger) if coarse(w) in examples),None)
 if example_word:
  example={'excluded_word':example_word,'realizable_word_in_same_old_class':examples[coarse(example_word)],'old_coarse_key':coarse(example_word),'exclusion_certificate':ledger[example_word],'purpose':'Refinement separates an impossible word from a realizable word in the same old coarse class.'}
  (out/'refinement_example.json').write_text(json.dumps(example,indent=2)+'\n')
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(w) for w in known)+Counter(derivative_word(w[::-1]) for w in known);tu=Counter(derivative_word(w) for w in unresolved)+Counter(derivative_word(w[::-1]) for w in unresolved)
 summary={'degree':7,'previous_lower_bound':lower,'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':0,'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(unresolved),'upper_lower_ratio':upper/lower,'new_exclusions_by_stage_words':dict(counts),'single_exclusions_by_marker_derivative':dict(byderivative),'new_exclusions_inside_previously_realized_coarse_classes':newly_refined,'certificates_checked':dict(checked),'realization_controls':len(known)*2,'full_passes':passes,'class_inventories':coverage,'complete_classification':upper==lower,'upper_bound_assumption':base['upper_bound_assumption'],'derivative_tail_classification':{'extends':sum(bool(tk[w]) for w in sextics),'does_not_extend':sum(not tk[w] and not tu[w] for w in sextics),'unresolved':sum(not tk[w] and bool(tu[w]) for w in sextics)},'audit_seconds':time.monotonic()-started}
 with gzip.open(out/'unresolved_canonical.txt.gz','wt') as h:
  for w in sorted(unresolved):h.write(w+'\n')
 with gzip.open(out/'exclusion_ledger.tsv.gz','wt') as h:
  h.write('canonical_word\texact_certificate_file_and_zero_based_line\n')
  for w,rule in sorted(ledger.items()):h.write(w+'\t'+rule+'\n')
 with (out/'derivative_tail_counts.tsv').open('w') as h:
  h.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
  for w in sextics:h.write(f'{w}\t{tk[w]}\t{tu[w]}\t'+('extends' if tk[w] else 'unresolved' if tu[w] else 'does_not_extend')+'\n')
 (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':main()
