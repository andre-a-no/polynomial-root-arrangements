"""Rebuild all new pair classes and replay every exact exclusion identity."""
import json,gzip,time,argparse
from pathlib import Path
from collections import Counter
from . import all_marker_pairs as m, jet_hermite as h, extrema_two_markers as two, anchor_model as am
from .words import derivative_word
ROOT=Path(__file__).resolve().parents[1]

def main(wait_for_workers=False):
 started=time.monotonic();out=ROOT/'results/stage10';base=json.loads((ROOT/'results/stage9/summary.json').read_text());known=set()
 for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz','results/stage6/certificates_n7_new.jsonl.gz'):
  with gzip.open(ROOT/name,'rt') as f:known.update(json.loads(line)['word'] for line in f)
 with gzip.open(ROOT/'results/stage9/unresolved_canonical.txt.gz','rt') as f:words=[line.strip() for line in f]
 assert len(words)==len(set(words)) and 2*len(words)==base['unresolved_words']
 assert 2*len(known)==base['certified_realizations'] and not known.intersection(words)
 controls={key for word in known for key in m.signatures(word)}
 inventory=Counter(key for word in words for key in m.signatures(word))
 expected_keys=sorted(set(inventory)-controls,key=lambda k:(tuple(v[2] for v in k[2]),k[3],m.family(k),k))
 keys=[m.freeze(k) for k in json.loads((out/'pair_keys.json').read_text())]
 assert keys==expected_keys,'Frozen all-pair inventory differs'
 coverages=json.loads((out/'key_coverages.json').read_text());assert coverages==[inventory[k] for k in keys]
 byfamily={family:[] for family in m.FAMILIES}
 for i,key in enumerate(keys):byfamily[m.family(key)].append(i)
 expected_pilot=sorted({indices[i*(len(indices)-1)//15] for indices in byfamily.values() if indices for i in range(16)})
 assert json.loads((out/'pilot_indices.json').read_text())==expected_pilot
 expected_high=[i for i,k in enumerate(keys) if k[2][0][0]==2 and k[2][1][0] in(4,5)]
 assert json.loads((out/'inflection_high_indices.json').read_text())==expected_high
 print('Input inventory verified:',len(keys),flush=True)
 plans=json.loads((out/'search_configuration.json').read_text());passes=[];bad={};family_certificates=Counter();total_certificates=0;new_conditions=0
 for pass_number,plan in enumerate(plans):
  if wait_for_workers:
   deadline=time.monotonic()+1800
   while True:
    logs=[out/f"{plan['prefix']}_{worker}.log" for worker in range(plan['workers'])]
    if all(path.exists() and path.read_text().splitlines() and path.read_text().splitlines()[-1].startswith('done ') for path in logs):break
    if time.monotonic()>deadline:raise TimeoutError('Workers did not complete '+plan['prefix'])
    time.sleep(2)
  expected=set(json.loads((out/plan['indices']).read_text())) if plan['indices'] else set(range(len(keys)))
  seen=set();statuses=Counter();checked=0;hermite=0
  for worker in range(plan['workers']):
   path=out/f"{plan['prefix']}_{worker}.jsonl"
   for line_number,line in enumerate(path.read_text().splitlines()):
    row=json.loads(line);idx=row['index'];key=m.freeze(row['key'])
    assert idx in expected and idx not in seen and key==keys[idx]
    assert row['degree']==plan['degree'] and row['seconds']==plan['seconds'] and row['primal']==plan['primal']
    assert row.get('fast',False)==plan.get('fast',False)
    seen.add(idx);statuses[row['status']]+=1
    if row['type']=='certificate':
     assert row['status']==0 and key not in controls
     assert type(row['certificate']['degree']) is int and 0<=row['certificate']['degree']<=plan['degree']
     # Deliberately use the original, uncached stage-nine constructor.
     h.verify('two',key,row['certificate']);checked+=1
     old_count=len(two.constraints(key)[1]);uses_new=any(kind=='B' and index>old_count for kind,index,mon,weight in row['certificate']['terms']);hermite+=uses_new
     family_certificates[m.family(key)]+=1
     bad.setdefault(key,(pass_number,path.name+':'+str(line_number)))
    else:assert row['status']!=0 and 'certificate' not in row
  assert seen==expected,'Incomplete finite pass '+plan['prefix']
  total_certificates+=checked;new_conditions+=hermite
  passes.append(dict(plan,done=len(seen),complete=True,status_counts=dict(statuses),certificates_checked=checked,certificates_using_hermite_conditions=hermite,numerical_failures=sum(v for k,v in statuses.items() if k not in(0,2))))
  print('Pass verified:',plan['prefix'],len(seen),'certificates',checked,flush=True)
 ledger={};new_by_pass=Counter();new_by_family=Counter()
 for word in words:
  matches=[(bad[key][0],key,bad[key][1]) for key in m.signatures(word) if key in bad]
  if not matches:continue
  pass_number,key,reference=min(matches)
  # Check every counted word through the original, separately reflected
  # construction, rather than trusting the optimized inventory orientation.
  assert key in set(m.signatures_independent(word))
  ledger[word]=(reference,key);new_by_pass[plans[pass_number]['prefix']]+=2;new_by_family[m.family(key)]+=2
 unresolved=set(words)-set(ledger);lower=base['certified_realizations'];upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger)
 assert upper-lower==2*len(unresolved)
 coarse=lambda w:min(am.signature(w),am.reflected(am.signature(w)))
 coarse_controls={coarse(w) for w in known};refined=2*sum(coarse(w) in coarse_controls for w in ledger)
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()))
 tk=Counter(derivative_word(w) for w in known)+Counter(derivative_word(w[::-1]) for w in known)
 tu=Counter(derivative_word(w) for w in unresolved)+Counter(derivative_word(w[::-1]) for w in unresolved)
 families=[{'family':family,'unknown_keys':len(byfamily[family]),'certificate_records':family_certificates[family],'new_excluded_words':new_by_family[family]} for family in m.FAMILIES]
 summary={'degree':7,'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':0,'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(unresolved),'realization_controls':2*len(known),'certificates_checked':total_certificates,'distinct_certified_keys':len(bad),'certificates_using_hermite_conditions':new_conditions,'new_exclusions_by_pass':dict(new_by_pass),'new_exclusions_inside_previously_realized_coarse_classes':refined,'all_pair_types':len(m.PAIRS),'new_pair_types':len(m.NEW_PAIRS),'new_reflection_families':len(m.FAMILIES),'all_keys':len(inventory),'unknown_keys':len(keys),'passes':passes,'family_results':families,'complete_classification':False,'upper_bound_assumption':base['upper_bound_assumption'],'derivative_tail_classification':{'extends':sum(bool(tk[w]) for w in sextics),'does_not_extend':sum(not tk[w] and not tu[w] for w in sextics),'unresolved':sum(not tk[w] and bool(tu[w]) for w in sextics)},'audit_seconds':time.monotonic()-started}
 with gzip.open(out/'unresolved_canonical.txt.gz','wt') as f:
  for word in sorted(unresolved):f.write(word+'\n')
 with gzip.open(out/'exclusion_ledger.tsv.gz','wt') as f:
  f.write('canonical_word\texact_certificate_file_and_zero_based_line\n')
  for word,(reference,key) in sorted(ledger.items()):f.write(word+'\t'+reference+'\n')
 with (out/'derivative_tail_counts.tsv').open('w') as f:
  f.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
  for word in sextics:f.write(f'{word}\t{tk[word]}\t{tu[word]}\t'+('extends' if tk[word] else 'unresolved' if tu[word] else 'does_not_extend')+'\n')
 if ledger:
  word=min(ledger);reference,key=ledger[word];filename,line=reference.split(':');row=json.loads((out/filename).read_text().splitlines()[int(line)])
  (out/'example_exclusion.json').write_text(json.dumps({'word':word,'reflection':word[::-1],'key':key,'certificate_reference':reference,'certificate':row['certificate']},indent=2)+'\n')
 (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--wait',action='store_true');args=parser.parse_args();main(args.wait)
