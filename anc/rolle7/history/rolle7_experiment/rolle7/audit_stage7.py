"""Independent replay and exact union against the frozen stage-six residual."""
import csv,gzip,json,time
from pathlib import Path
from collections import Counter
from . import extremal_envelope as e,first_extremum as f,paired_extrema as p,extremum_cover as c
from .words import derivative_word
ROOT=Path(__file__).resolve().parents[1]
def canon(key):
 k=(key[0],tuple(key[1]));return min(k,e.reflected(k))
def rows(paths):
 for path in paths:
  for i,line in enumerate(path.read_text().splitlines()):yield path,i,json.loads(line)

def main():
 started=time.monotonic();out=ROOT/'results/stage7';base=json.loads((ROOT/'results/stage6/summary.json').read_text())
 with gzip.open(ROOT/'results/stage6/unresolved_canonical.txt.gz','rt') as h:words=[w.strip() for w in h]
 known=set()
 for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz','results/stage6/certificates_n7_new.jsonl.gz'):
  with gzip.open(ROOT/name,'rt') as h:known.update(json.loads(line)['word'] for line in h)
 assert len(words)==len(set(words)) and 2*len(words)==base['unresolved_words'] and 2*len(known)==base['certified_realizations']
 controls={canon(e.signature(w)) for w in known};inventory={canon(e.signature(w)) for w in words}-controls
 frozen=[canon(k) for k in json.loads((out/'envelope_keys.json').read_text())]
 if len(frozen)!=len(set(frozen)) or set(frozen)!=inventory:raise ValueError('Frozen class inventory differs')
 bad={};ledger={};counts=Counter();checked=Counter();passes={};direct_bad=set()
 configs=[('envelope','envelope_d12_*_4.jsonl',e),('first_extremum','extremum_d9_*_4.jsonl',f),('paired_extrema','paired_d7_*_4.jsonl',p),('extremum_cover','extremum_cover_d10_*_4.jsonl',c)]
 for name,pattern,module in configs:
  actual=[];group_bad={};numerical_failures=0
  for path,i,r in rows(sorted(out.glob(pattern))):
   key=canon(r['key']);actual.append(key)
   if name=='extremum_cover':numerical_failures+=r['statistics']['numerical_failures']
   if key not in inventory:raise ValueError('Foreign target')
   if r['type']!='certificate':
    numerical_failures+=r.get('status',2) not in(0,2)
    continue
   module.verify(r['key'],r['certificate']);checked[name]+=1
   if key in controls:raise ValueError('Certificate hits a certified realization')
   group_bad[key]=path.name+':'+str(i)
  if name=='extremum_cover':
   expected=inventory-direct_bad;cover_frozen=[canon(k) for k in json.loads((out/'extremum_cover_keys.json').read_text())]
   if len(cover_frozen)!=len(set(cover_frozen)) or set(cover_frozen)!=expected:raise ValueError('Cover inventory differs from direct-pass residual')
  else:expected=inventory
  if len(actual)!=len(set(actual)) or not set(actual)<=expected:raise ValueError('Repeated or foreign pass target')
  passes[name]={'done':len(actual),'total':len(expected),'complete':set(actual)==expected,'numerical_failures':numerical_failures}
  if name in('envelope','first_extremum'):direct_bad.update(group_bad)
  for w in words:
   key=canon(e.signature(w))
   if key in group_bad and w not in ledger:ledger[w]=group_bad[key];counts[name]+=2
  bad.update(group_bad)
 # Recover the retry inventory from the original statuses and union before
 # retry, rather than trusting the saved selection.
 retry_expected=set()
 for family,pattern,degree in [('envelope','envelope_d12_*_4.jsonl',12),('extremum','extremum_d9_*_4.jsonl',9),('paired','paired_d7_*_4.jsonl',7)]:
  for path,i,r in rows(sorted(out.glob(pattern))):
   k=canon(r['key'])
   if r['status'] not in(0,2) and k not in bad:retry_expected.add((family,k,degree))
 frozen_retry=[(r['family'],canon(r['key']),r['degree']) for r in json.loads((out/'retry_targets.json').read_text())]
 if len(frozen_retry)!=len(set(frozen_retry)) or set(frozen_retry)!=retry_expected:raise ValueError('Retry inventory mismatch')
 retry_actual=[];retry_bad={};retry_failures=0
 for path,i,r in rows(sorted(out.glob('retry_extrema_*_4.jsonl'))):
  k=canon(r['key']);retry_actual.append((r['family'],k,r['degree']));retry_failures+=r['status'] not in(0,2)
  if r['type']!='certificate':continue
  module={'envelope':e,'extremum':f,'paired':p}[r['family']];module.verify(r['key'],r['certificate']);checked['alternate_primal']+=1
  if k in controls:raise ValueError('Retry certificate hits a realization')
  retry_bad[k]=path.name+':'+str(i)
 if len(retry_actual)!=len(set(retry_actual)) or not set(retry_actual)<=retry_expected:raise ValueError('Repeated or foreign retry target')
 passes['alternate_primal']={'done':len(retry_actual),'total':len(retry_expected),'complete':set(retry_actual)==retry_expected,'numerical_failures':retry_failures}
 for w in words:
  k=canon(e.signature(w))
  if k in retry_bad and w not in ledger:ledger[w]=retry_bad[k];counts['alternate_primal']+=2
 bad.update(retry_bad)
 unresolved=set(words)-set(ledger)
 lower=base['certified_realizations'];upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger)
 assert upper-lower==2*len(unresolved)
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(w) for w in known)+Counter(derivative_word(w[::-1]) for w in known);tu=Counter(derivative_word(w) for w in unresolved)+Counter(derivative_word(w[::-1]) for w in unresolved)
 summary={'degree':7,'previous_lower_bound':lower,'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':0,'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(unresolved),'upper_lower_ratio':upper/lower,'new_exclusions_by_stage_words':dict(counts),'certificates_checked':dict(checked),'excluded_class_pairs':len(bad),'input_unknown_class_pairs':len(inventory),'realization_controls':len(known)*2,'full_passes':passes,'complete_classification':upper==lower,'upper_bound_assumption':base['upper_bound_assumption'],'derivative_tail_classification':{'extends':sum(bool(tk[w]) for w in sextics),'does_not_extend':sum(not tk[w] and not tu[w] for w in sextics),'unresolved':sum(not tk[w] and bool(tu[w]) for w in sextics)},'audit_seconds':time.monotonic()-started}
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
