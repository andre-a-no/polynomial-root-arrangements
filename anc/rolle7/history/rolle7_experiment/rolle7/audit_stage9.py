"""Exact replay and inventory validation of checkpoint-nine Hermite conditions."""
import gzip,json,time
from pathlib import Path
from collections import Counter
from . import jet_hermite as h, anchor_model as am
from .words import derivative_word
ROOT=Path(__file__).resolve().parents[1]

def main():
 start=time.monotonic();out=ROOT/'results/stage9';base=json.loads((ROOT/'results/stage8/summary.json').read_text())
 plans=json.loads((out/'search_configuration.json').read_text());known=set()
 for name in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz','results/stage6/certificates_n7_new.jsonl.gz'):
  with gzip.open(ROOT/name,'rt') as f:known.update(json.loads(line)['word'] for line in f)
 with gzip.open(ROOT/'results/stage8/unresolved_canonical.txt.gz','rt') as f:words=[line.strip() for line in f]
 assert len(words)==len(set(words)) and 2*len(words)==base['unresolved_words']
 assert 2*len(known)==base['certified_realizations'] and not(known & set(words))
 inventories={};controls={};keys={};summary_inventory={}
 for mode in ('one','two'):
  m=h.module(mode);controls[mode]={m.canon(k) for w in known for k in m.signatures(w)}
  inventory=Counter(m.canon(k) for w in words for k in m.signatures(w));inventories[mode]=inventory
  expected=sorted(set(inventory)-controls[mode],key=lambda k:(-inventory[k],k))
  keys[mode]=[m.freeze(k) for k in json.loads((out/(mode+'_keys.json')).read_text())]
  assert keys[mode]==expected,'Input inventory/order differs'
  summary_inventory[mode]={'all_classes':len(inventory),'known_realizable_classes':len(set(inventory)&controls[mode]),'unknown_classes':len(expected)}
 ledger={};counts={};passes=[];cert_total=0;hermite_certificates=0
 for plan in plans:
  mode=plan['mode'];m=h.module(mode);actual=[];statuses=Counter();bad={};certificates=0;hermite_used=0
  expected=json.loads((out/plan['indices']).read_text()) if plan.get('indices') else list(range(plan['start'],min(plan['stop'],len(keys[mode]))))
  if plan.get('selection')=='evenly_spaced_128':
   assert expected==[i*(len(keys[mode])-1)//127 for i in range(128)]
  assert len(expected)==len(set(expected)) and all(0<=idx<len(keys[mode]) for idx in expected)
  for worker in range(plan['workers']):
   path=out/f"{plan['prefix']}_{mode}_d{plan['degree']}_{worker}.jsonl"
   for line_number,line in enumerate(path.read_text().splitlines()):
    row=json.loads(line);idx=row['index'];key=m.freeze(row['key']);actual.append(idx);statuses[row['status']]+=1
    assert key==keys[mode][idx] and row['mode']==mode and row['degree']==plan['degree']
    assert row['seconds']==plan['seconds'] and row.get('primal',False)==plan.get('primal',False)
    assert idx in expected
    if row['type']=='certificate':
     assert row['status']==0
     h.verify(mode,key,row['certificate']);assert key not in controls[mode]
     old_count=len(m.constraints(key)[1])
     hermite_used+=any(kind=='B' and index>old_count for kind,index,mon,weight in row['certificate']['terms'])
     bad[key]=path.name+':'+str(line_number);certificates+=1
    else:assert row['status']!=0 and 'certificate' not in row
  assert sorted(actual)==sorted(expected),'Incomplete or duplicate search pass'
  before=len(ledger)
  if bad:
   for word in words:
    if word in ledger:continue
    for key in m.signatures(word):
     key=m.canon(key)
     if key in bad:ledger[word]=bad[key];break
  name=plan['prefix']+'_'+mode
  counts[name]=2*(len(ledger)-before);cert_total+=certificates;hermite_certificates+=hermite_used
  passes.append(dict(plan,done=len(actual),complete=True,certificates=certificates,certificates_using_added_hermite_conditions=hermite_used,status_counts=dict(statuses),numerical_failures=sum(v for k,v in statuses.items() if k not in(0,2))))
 unresolved=set(words)-set(ledger);lower=base['certified_realizations'];upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger)
 assert upper-lower==2*len(unresolved)
 coarse=lambda w:min(am.signature(w),am.reflected(am.signature(w)))
 coarse_controls={coarse(w) for w in known}
 refined=2*sum(coarse(w) in coarse_controls for w in ledger)
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()))
 tk=Counter(derivative_word(w) for w in known)+Counter(derivative_word(w[::-1]) for w in known)
 tu=Counter(derivative_word(w) for w in unresolved)+Counter(derivative_word(w[::-1]) for w in unresolved)
 result={'degree':7,'previous_lower_bound':lower,'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':0,'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(unresolved),'new_exclusions_by_stage_words':counts,'certificates_checked':cert_total,'certificates_using_added_hermite_conditions':hermite_certificates,'realization_controls':2*len(known),'class_inventories':summary_inventory,'passes':passes,'complete_classification':False,'upper_bound_assumption':base['upper_bound_assumption'],'derivative_tail_classification':{'extends':sum(bool(tk[w]) for w in sextics),'does_not_extend':sum(not tk[w] and not tu[w] for w in sextics),'unresolved':sum(not tk[w] and bool(tu[w]) for w in sextics)},'audit_seconds':time.monotonic()-start}
 result['new_exclusions_inside_previously_realized_coarse_classes']=refined
 if ledger:
  word=min(ledger);filename,line=ledger[word].split(':');record=json.loads((out/filename).read_text().splitlines()[int(line)])
  (out/'example_exclusion.json').write_text(json.dumps({'word':word,'reflection':word[::-1],'certificate_reference':ledger[word],'model':record['mode'],'key':record['key'],'certificate':record['certificate'],'verification':'jet_hermite.verify(model,key,certificate)'},indent=2)+'\n')
 with gzip.open(out/'unresolved_canonical.txt.gz','wt') as f:
  for word in sorted(unresolved):f.write(word+'\n')
 with gzip.open(out/'exclusion_ledger.tsv.gz','wt') as f:
  f.write('canonical_word\texact_certificate_file_and_zero_based_line\n')
  for word,ref in sorted(ledger.items()):f.write(word+'\t'+ref+'\n')
 with (out/'derivative_tail_counts.tsv').open('w') as f:
  f.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
  for word in sextics:f.write(f'{word}\t{tk[word]}\t{tu[word]}\t'+('extends' if tk[word] else 'unresolved' if tu[word] else 'does_not_extend')+'\n')
 (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
