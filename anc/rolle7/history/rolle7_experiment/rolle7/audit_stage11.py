"""Exact audit of the many-node identities, finite inputs and word union."""
import json,gzip,time,argparse
from pathlib import Path
from collections import Counter
from . import multinode as m,jet_hermite as h,all_marker_pairs as ap,extrema_marker as one,extrema_two_markers as two,anchor_model as am
from .words import derivative_word
ROOT=Path(__file__).resolve().parents[1]

def signatures(mode,word,independent=False):
 if mode=='one':return (one.canon(k) for k in one.signatures(word))
 return ap.signatures_independent(word,pairs=ap.PAIRS) if independent else ap.signatures(word,pairs=ap.PAIRS)

def main(wait=False):
 started=time.monotonic();out=ROOT/'results/stage11';base=json.loads((ROOT/'results/stage10/summary.json').read_text());known=set()
 for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz','results/stage6/certificates_n7_new.jsonl.gz'):
  with gzip.open(ROOT/name,'rt') as f:known.update(json.loads(line)['word'] for line in f)
 with gzip.open(ROOT/'results/stage10/unresolved_canonical.txt.gz','rt') as f:words=[line.strip() for line in f]
 assert len(words)==len(set(words)) and len(words)*2==base['unresolved_words'] and len(known)*2==base['certified_realizations'] and not known.intersection(words)
 keys={};controls={};inventories={};inventory_summary={}
 for mode in ('one','two'):
  module=one if mode=='one' else two
  controls[mode]={key for word in known for key in signatures(mode,word)}
  inventory=Counter(key for word in words for key in signatures(mode,word));inventories[mode]=inventory
  sortkey=(lambda k:(k[4],k)) if mode=='one' else (lambda k:(tuple(v[2] for v in k[2]),k[3],ap.family(k),k))
  expected=sorted(set(inventory)-controls[mode],key=sortkey)
  keys[mode]=[module.freeze(k) for k in json.loads((out/(mode+'_keys.json')).read_text())]
  assert keys[mode]==expected
  assert json.loads((out/(mode+'_coverages.json')).read_text())==[inventory[k] for k in expected]
  inventory_summary[mode]={'all_keys':len(inventory),'unknown_keys':len(expected),'known_realizable_keys':len(set(inventory)&controls[mode])}
 families=sorted({min(pair,ap.pair_reflected(pair)) for pair in ap.PAIRS});groups={family:[] for family in families}
 for i,key in enumerate(keys['two']):groups[ap.family(key)].append(i)
 expected_pilot=sorted({inds[j*(len(inds)-1)//15] for inds in groups.values() if inds for j in range(16)})
 expected_one_pilot=sorted({j*(len(keys['one'])-1)//191 for j in range(192)})
 expected_critical=[i for i,k in enumerate(keys['two']) if k[2][0][0]==k[2][1][0]==1]
 productive={tuple(tuple(v) for v in row['family']) for row in base['family_results'] if row['new_excluded_words']>0}
 expected_productive=[i for i,k in enumerate(keys['two']) if ap.family(k) in productive]
 for filename,expected in [('pair_pilot_indices.json',expected_pilot),('one_pilot_indices.json',expected_one_pilot),('critical_pairs_indices.json',expected_critical),('productive_pairs_indices.json',expected_productive),('focus_pairs_indices.json',sorted(set(expected_critical)|set(expected_productive)))]:
  assert json.loads((out/filename).read_text())==expected,filename
 print('All input inventories and selections verified',flush=True)
 plans=json.loads((out/'search_configuration.json').read_text());passes=[];bad={'one':{},'two':{}};checked=0;usesB=0;usesE=0
 for pass_number,plan in enumerate(plans):
  mode=plan['mode'];module=one if mode=='one' else two
  if wait:
   deadline=time.monotonic()+2400
   while True:
    logs=[out/f"{plan['prefix']}_{i}.log" for i in range(plan['workers'])]
    if all(path.exists() and path.read_text().splitlines() and path.read_text().splitlines()[-1].startswith('done ') for path in logs):break
    if time.monotonic()>deadline:raise TimeoutError(plan['prefix'])
    time.sleep(2)
  expected=set(json.loads((out/plan['indices']).read_text())) if plan['indices'] else set(range(len(keys[mode])))
  seen=set();statuses=Counter();certs=0;newB=0;newE=0
  for worker in range(plan['workers']):
   path=out/f"{plan['prefix']}_{worker}.jsonl"
   for line_number,line in enumerate(path.read_text().splitlines()):
    row=json.loads(line);idx=row['index'];key=module.freeze(row['key'])
    assert idx in expected and idx not in seen and key==keys[mode][idx] and row['mode']==mode
    assert row['degree']==plan['degree'] and row['seconds']==plan['seconds'] and row['primal']==plan['primal']
    assert row.get('prune_positive',False)==plan.get('prune_positive',False)
    seen.add(idx);statuses[row['status']]+=1
    if row['type']=='certificate':
     assert row['status']==0 and key not in controls[mode]
     assert type(row['certificate']['degree']) is int and 0<=row['certificate']['degree']<=plan['degree']
     m.verify(mode,key,row['certificate']);oldE,oldB=h.constraints(mode,key)
     newE+=any(kind=='E' and index>=len(oldE) for kind,index,mon,weight in row['certificate']['terms'])
     newB+=any(kind=='B' and index>len(oldB) for kind,index,mon,weight in row['certificate']['terms'])
     certs+=1;bad[mode].setdefault(key,(pass_number,path.name+':'+str(line_number)))
    else:assert row['status']!=0 and 'certificate' not in row
  assert seen==expected,'Incomplete or duplicate pass '+plan['prefix']
  checked+=certs;usesE+=newE;usesB+=newB
  passes.append(dict(plan,done=len(seen),complete=True,certificates_checked=certs,using_added_equalities=newE,using_added_inequalities=newB,status_counts=dict(statuses),numerical_failures=sum(v for k,v in statuses.items() if k not in(0,2))))
  print('Pass verified',plan['prefix'],len(seen),'certificates',certs,flush=True)
 ledger={};new_by_pass=Counter();new_by_mode=Counter();new_families=Counter()
 for word in words:
  matches=[]
  for mode in ('one','two'):
   matches.extend((bad[mode][key][0],mode,key,bad[mode][key][1]) for key in signatures(mode,word) if key in bad[mode])
  if not matches:continue
  pass_number,mode,key,reference=min(matches)
  assert key in set(signatures(mode,word,independent=True))
  assert key in set(signatures(mode,word[::-1],independent=True))
  ledger[word]=(mode,key,reference);new_by_pass[plans[pass_number]['prefix']]+=2;new_by_mode[mode]+=2
  if mode=='two':new_families[ap.family(key)]+=2
 unresolved=set(words)-set(ledger);lower=base['certified_realizations'];upper=base['upper_bound_conditional_on_degree6_completeness']-len(ledger)*2
 assert upper-lower==2*len(unresolved)
 coarse=lambda w:min(am.signature(w),am.reflected(am.signature(w)))
 coarse_controls={coarse(w) for w in known};refined=sum(coarse(w) in coarse_controls for w in ledger)*2
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(w) for w in known)+Counter(derivative_word(w[::-1]) for w in known);tu=Counter(derivative_word(w) for w in unresolved)+Counter(derivative_word(w[::-1]) for w in unresolved)
 result={'degree':7,'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':0,'newly_excluded_words':len(ledger)*2,'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(unresolved),'certificates_checked':checked,'distinct_certified_keys':{mode:len(v) for mode,v in bad.items()},'certificates_using_added_equalities':usesE,'certificates_using_added_inequalities':usesB,'new_exclusions_by_pass':dict(new_by_pass),'new_exclusions_by_model':dict(new_by_mode),'new_exclusions_inside_previously_realized_coarse_classes':refined,'pair_family_results':[{'family':f,'new_excluded_words':n} for f,n in sorted(new_families.items())],'inventories':inventory_summary,'passes':passes,'realization_controls':len(known)*2,'complete_classification':False,'upper_bound_assumption':base['upper_bound_assumption'],'derivative_tail_classification':{'extends':sum(bool(tk[w]) for w in sextics),'does_not_extend':sum(not tk[w] and not tu[w] for w in sextics),'unresolved':sum(not tk[w] and bool(tu[w]) for w in sextics)},'audit_wall_seconds':time.monotonic()-started}
 with gzip.open(out/'unresolved_canonical.txt.gz','wt') as f:
  for word in sorted(unresolved):f.write(word+'\n')
 with gzip.open(out/'exclusion_ledger.tsv.gz','wt') as f:
  f.write('canonical_word\tmodel\texact_certificate_file_and_zero_based_line\n')
  for word,(mode,key,ref) in sorted(ledger.items()):f.write(word+'\t'+mode+'\t'+ref+'\n')
 with (out/'derivative_tail_counts.tsv').open('w') as f:
  f.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
  for word in sextics:f.write(f'{word}\t{tk[word]}\t{tu[word]}\t'+('extends' if tk[word] else 'unresolved' if tu[word] else 'does_not_extend')+'\n')
 if ledger:
  word=min(ledger);mode,key,ref=ledger[word];filename,line=ref.split(':');row=json.loads((out/filename).read_text().splitlines()[int(line)])
  (out/'example_exclusion.json').write_text(json.dumps({'word':word,'reflection':word[::-1],'mode':mode,'key':key,'certificate_reference':ref,'certificate':row['certificate']},indent=2)+'\n')
 (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--wait',action='store_true');args=parser.parse_args();main(args.wait)
