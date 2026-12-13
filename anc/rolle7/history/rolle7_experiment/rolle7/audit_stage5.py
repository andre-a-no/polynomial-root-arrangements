"""Exact certificate replay and disjoint counting for the fifth continuation."""
import gzip,json,time
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from . import primitive,cubic_remainders as cr,joint_cubic as jc,tower_remainders as tr,joint_inflections as ji,gap_charts as gc
from .words import derivative_word
ROOT=Path(__file__).resolve().parents[1]

def read(p):
 with p.open() as f:
  for i,line in enumerate(f):yield i,json.loads(line)

def main():
 t=time.monotonic();out=ROOT/'results/stage5';base=json.loads((ROOT/'results/stage4/summary.json').read_text())
 with gzip.open(ROOT/'results/stage4/unresolved_canonical.txt.gz','rt') as f:words=[w.strip() for w in f]
 known=[]
 for path in ('results/certificates_n7.jsonl.gz','results/stage3/certificates_n7_new.jsonl.gz'):
  with gzip.open(ROOT/path,'rt') as f:known.extend(json.loads(line)['word'] for line in f)
 known=sorted(set(known));excluded=np.zeros(len(words),dtype=bool);ledger=['']*len(words);counts=Counter();checked=Counter();passcounts={}
 if 2*len(words)!=base['unresolved_words'] or 2*len(known)!=base['certified_realizations']:
  raise ValueError('Previous checkpoint count mismatch')
 if len(words)!=len(set(words)) or any(w>=w[::-1] for w in words+known):
  raise ValueError('Input is not a unique canonical reflection corpus')
 def apply(hits,family):
  for i,rule in enumerate(hits):
   if rule and not excluded[i]:excluded[i]=True;ledger[i]=rule;counts[family]+=1
 def primitive_ref(k):return(k[0][::-1],-k[1])
 for name,module,prefix,signature,reflect in (('primitive10',primitive,'primitive10',primitive.signature,primitive_ref),('gap_charts',gc,'gapcharts',primitive.signature,primitive_ref),('cubic_remainder',cr,'remainder',cr.signature,cr.reflected),('joint_cubic',jc,'joint',jc.signature,jc.reflected)):
  bad={};control={signature(w) for w in known}|{signature(w[::-1]) for w in known};files=sorted(out.glob(prefix+'*.jsonl'))
  for p in files:
   for i,r in read(p):
    if r['type']!='certificate':continue
    key=tuple(r['key'])
    if name=='primitive10':module.verify(*key,r['certificate'])
    else:module.verify(key,r['certificate'])
    checked[name]+=1
    for k in(key,reflect(key)):
     if k in control:raise ValueError('New exclusion hits a certified realization')
     bad[k]=p.name+':'+str(i)
  apply([bad.get(signature(w),'') for w in words],name)
  print(name,'total excluded words',2*int(excluded.sum()),flush=True)
 bad=defaultdict(list);controls=defaultdict(list)
 for w in known:
  for ww in(w,w[::-1]):
   k=tr.signature(ww);controls[k[:2]].append(k)
 for p in sorted(out.glob('tower*.jsonl')):
  for i,r in read(p):
   if r['type']!='certificate':continue
   key=tuple(r['key']);tr.verify(key,r['certificate']);checked['tower_remainders']+=1
   for k in(key,tr.reflected(key)):
    if any(tr.implies(c,k) for c in controls[k[:2]]):raise ValueError('Divided-difference implication hits realization')
    bad[k[:2]].append((k,p.name+':'+str(i)))
 hits=[]
 for w in words:
  k=tr.signature(w);hits.append(next((rule for needed,rule in bad[k[:2]] if tr.implies(k,needed)),''))
 apply(hits,'tower_remainders');print('tower total excluded words',2*int(excluded.sum()),flush=True)
 inflection_bad={};controls={k for w in known for ww in(w,w[::-1]) for k in ji.signatures(ww)}
 for p in sorted(out.glob('inflection*.jsonl')):
  for i,r in read(p):
   if r['type']!='certificate':continue
   key=tuple(r['key']);ji.verify(key,r['certificate']);checked['three_inflections']+=1
   for k in(key,ji.reflected(key)):
    if k in controls:raise ValueError('Three-inflection certificate hits a realization')
    inflection_bad[k]=p.name+':'+str(i)
 apply([next((inflection_bad[k] for k in ji.signatures(w) if k in inflection_bad),'') for w in words],'three_inflections')
 lower=2*len(known);upper=base['upper_bound_conditional_on_degree6_completeness']-2*int(excluded.sum());stats=[]
 for p in sorted(out.glob('*.stats.json')):
  if p.name=='summary.json':continue
  stats.append(dict(file=p.name,**json.loads(p.read_text())))
 # Verify that every claimed complete new-family pass visits the frozen keys.
 for family,degree,workers,inputname in (('remainder',5,4,'cubic_keys.json'),('remainder',6,3,'cubic_keys.json'),('joint',5,3,'cubic_keys.json'),('tower',6,3,'tower_keys.json'),('primitive10',10,4,'primitive_keys.json'),('gapcharts',6,3,'primitive_keys.json')):
  expected={tuple(k) for k in json.loads((out/inputname).read_text())};found=[];completefiles=[]
  for p in sorted(out.glob(f'{family}_d{degree}_full_*_{workers}.jsonl')):
   found.extend(tuple(r['key']) for i,r in read(p))
   if p.with_suffix('.stats.json').exists():completefiles.append(json.loads(p.with_suffix('.stats.json').read_text()))
  if len(found)!=len(set(found)) or not set(found)<=expected:raise ValueError('Repeated or foreign input key')
  passcounts[f'{family}_degree{degree}']={'done':len(found),'total':len(expected),'complete':set(found)==expected and len(completefiles)==workers and all(x['done']==x['total'] for x in completefiles)}
 for family,degree,tag,workers,inputname in (('joint',6,'priority',2,'joint_priority_keys.json'),('inflection',5,'targeted',3,'inflection_targeted_keys.json'),('inflection',6,'targeted',3,'inflection_targeted_keys.json'),('gapcharts',6,'depth3',3,'primitive_keys.json')):
  path=out/inputname
  if not path.exists():continue
  expected={tuple(k) for k in json.loads(path.read_text())};found=[];completefiles=[]
  for p in out.glob(f'{family}_d{degree}_{tag}_*_{workers}.jsonl'):
   found.extend(tuple(r['key']) for i,r in read(p))
   if p.with_suffix('.stats.json').exists():completefiles.append(json.loads(p.with_suffix('.stats.json').read_text()))
  if len(found)!=len(set(found)) or not set(found)<=expected:raise ValueError('Selected input coverage mismatch')
  passcounts[f'{family}_degree{degree}_{tag}']={'done':len(found),'total':len(expected),'complete':set(found)==expected and len(completefiles)==workers and all(x['done']==x['total'] for x in completefiles),'scope':'all remaining primitive keys' if family=='gapcharts' else 'selected classes, not full residual'}
 tail_known=Counter(derivative_word(w) for w in known)+Counter(derivative_word(w[::-1]) for w in known);tail_unknown=Counter()
 for i,w in enumerate(words):
  if not excluded[i]:tail_unknown.update((derivative_word(w),derivative_word(w[::-1])))
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tails={'extends':sum(bool(tail_known[w]) for w in sextics),'does_not_extend':sum(not tail_known[w] and not tail_unknown[w] for w in sextics),'unresolved':sum(not tail_known[w] and bool(tail_unknown[w]) for w in sextics)}
 summary={'degree':7,'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'newly_excluded_words':2*int(excluded.sum()),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':upper-lower,'new_exclusions_by_stage_words':{k:2*v for k,v in counts.items()},'certificates_checked':dict(checked),'upper_lower_ratio':upper/lower,'complete_classification':upper==lower,'upper_bound_assumption':base['upper_bound_assumption'],'full_passes':passcounts,'finite_search_results':stats,'derivative_tail_classification':tails,'audit_seconds':round(time.monotonic()-t,2)}
 (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 with gzip.open(out/'unresolved_canonical.txt.gz','wt',compresslevel=9) as f:
  for i,w in enumerate(words):
   if not excluded[i]:f.write(w+'\n')
 with gzip.open(out/'exclusion_ledger.tsv.gz','wt',compresslevel=9) as f:
  f.write('canonical_word\texact_certificate_file_and_zero_based_line\n')
  for i,w in enumerate(words):
   if excluded[i]:f.write(w+'\t'+ledger[i]+'\n')
 with (out/'derivative_tail_counts.tsv').open('w') as f:
  f.write('sextic_word\tcertified_septic_words\tunresolved_septic_words\tstatus\n')
  for w in sextics:f.write(f'{w}\t{tail_known[w]}\t{tail_unknown[w]}\t'+('extends' if tail_known[w] else 'unresolved' if tail_unknown[w] else 'does_not_extend')+'\n')
 print(json.dumps({k:v for k,v in summary.items() if k!='finite_search_results'},indent=2),flush=True)
if __name__=='__main__':main()
