"""Replay exact partial covers and audit finite-search accounting."""
import json,gzip,shutil,time
from collections import Counter
from fractions import Fraction as F
from .stage13_common import ROOT,known_records
from . import ordered_root_boxes as b,primitive as p
from .words import derivative_word,validate_word
from .witnesses import verify_witness
from .search import reflected
from prepare_stage15_controls import normalized_box

OUT=ROOT/'results/stage15'
def canonical_json(x):return json.dumps(x,sort_keys=True,separators=(',',':'))
def reconstruct_leaves(record):
 tail=record['tail'];sign=record['mean_sign'];N=record['grid'];eps=record['epsilon'];mode=record.get('bound_mode','termwise');rows=[];kinds=Counter()
 def walk(box,node,depth):
  reason,narrow=b.classify(tail,sign,box,N,eps,mode)
  if 'kind' in node:
   kinds[node['kind']]+=1
   if node['kind'] in ('boundary','open'):rows.append({'box':narrow,'reason':node,'depth':depth})
   return
  left,right=b.split(narrow,node['axis']);walk(left,node['left'],depth+1);walk(right,node['right'],depth+1)
 walk(((0,)*4,(N,)*4),record['tree'],0)
 return rows,kinds

def main():
 start=time.monotonic();previous=json.loads((ROOT/'results/stage14/summary.json').read_text())
 with gzip.open(ROOT/'results/stage14/unresolved_canonical.txt.gz','rt') as f:remaining=[l.strip() for l in f]
 assert len(remaining)==len(set(remaining))==previous['unresolved_words']//2
 assert all(w<w[::-1] for w in remaining)
 remaining=set(remaining);plan=json.loads((ROOT/'results/stage14/tail_square_plan.json').read_text())['rows'][:2]
 targets={i:sorted(v for w in remaining for v in (w,w[::-1]) if derivative_word(v)==row['tail']) for i,row in enumerate(plan)}
 for i,row in enumerate(plan):
  assert len(targets[i])==18
  assert {p.signature(w) for w in targets[i]}=={(row['tail'],row['mean_sign'])}
 known=known_records();assert 2*len(known)==previous['certified_realizations'] and not (set(known)&remaining)
 controls=json.loads((OUT/'realized_controls.json').read_text());assert len(controls)==32
 known_words=sorted(known)
 for i,r in enumerate(controls):
  w=r['word'];assert w==known_words[i*(len(known_words)-1)//31] and r['certificate']==known[w]
  verify_witness(w,r['certificate'],7);assert (r['tail'],r['mean_sign'])==p.signature(w)
  box=normalized_box(w,r['certificate'],r['grid']);assert canonical_json(box)==canonical_json(r['box'])
  assert b.classify(r['tail'],r['mean_sign'],box,r['grid'],0,'centered')[0] is None
 attempts=[];new={}
 for i in range(2):
  rows=[json.loads(l) for l in (OUT/f'realization_attempts_{i}.jsonl').read_text().splitlines()]
  assert len(rows)==576 and {r['id'] for r in rows}==set(range(576))
  for r in rows:
   assert r['target_index']==r['id']//32 and r['trial']==r['id']%32 and r['maxiter']==300
   assert r['target']==targets[i][r['target_index']]
   assert r['status'] in ('attempted','numerical_failure')
  witnesses=[json.loads(l) for l in (OUT/f'realization_witnesses_{i}.jsonl').read_text().splitlines()]
  for r in witnesses:
   w=r['word'];assert w in remaining;verify_witness(w,r['certificate'],7);verify_witness(w[::-1],reflected(r['certificate']),7)
   assert rows[r['source_attempt']]['certified_word']==w;new[w]=r['certificate']
  assert {r['word'] for r in witnesses}=={r['certified_word'] for r in rows if 'certified_word' in r}
  attempts.append({'index':i,'tail':plan[i]['tail'],'targets':18,'starts':576,'status_counts':dict(Counter(r['status'] for r in rows)),
   'failure_reasons':dict(Counter(r['error'] for r in rows if r['status']=='numerical_failure')),'new_realizations':2*len(witnesses),
   'largest_numerical_margin':max(r['statistics']['scaled_margin'] for r in rows if r['status']=='attempted')})
 # This checkpoint has no new realizations. Refuse accidental stale accounting.
 assert not new
 covers=[];full_certificates={};expected={f'boxes_{mode}_{i}.json' for mode in ('pilot','refined','centered_pilot','centered_refined') for i in range(2)}
 assert {x.name for x in OUT.glob('boxes_*.json')}==expected
 for path in sorted(OUT.glob('boxes_*.json')):
  r=json.loads(path.read_text());i=r['index'];assert (r['tail'],r['mean_sign'])==(plan[i]['tail'],plan[i]['mean_sign'])
  counts=b.verify(r['tail'],r['mean_sign'],r['grid'],r['epsilon'],r['tree'],bound_mode=r.get('bound_mode','termwise'))
  assert counts==r['verified_counts'];leaves,kinds=reconstruct_leaves(r)
  assert Counter(map(canonical_json,leaves))==Counter(map(canonical_json,r['remaining_boxes']))
  count=sum(kinds.values());assert r['statistics']['nodes']==2*count-1 and r['statistics']['splits']==count-1
  assert r['statistics']['nodes']<=r['budget']
  assert max((v['depth'] for v in leaves),default=0)<=r['maxdepth']
  for kind,n in kinds.items():assert r['statistics'].get(kind,0)==n
  assert r['full_family_exclusion']==(counts['open']==counts['boundary']==0)
  assert r['core_exclusion']==(counts['open']==0)
  if r['full_family_exclusion']:
   b.verify(r['tail'],r['mean_sign'],r['grid'],r['epsilon'],r['tree'],complete=True,bound_mode=r.get('bound_mode','termwise'))
   key=(r['tail'],r['mean_sign']);assert key not in full_certificates
   full_certificates[key]=str(path.relative_to(ROOT))
  else:
   try:b.verify(r['tail'],r['mean_sign'],r['grid'],r['epsilon'],r['tree'],complete=True,bound_mode=r.get('bound_mode','termwise'))
   except ValueError:pass
   else:raise AssertionError('Incomplete tree accepted as complete')
  by_gap={}
  for g in range(5):
   group=[v for v in leaves if v['reason'].get('gap')==g]
   if group:by_gap[str(g)]={'boxes':len(group),'coordinate_hull':[[str(F(min(v['box'][0][j] for v in group),r['grid'])),str(F(max(v['box'][1][j] for v in group),r['grid']))] for j in range(4)]}
  covers.append({'file':str(path.relative_to(ROOT)),'index':i,'tail':r['tail'],'mean_sign':r['mean_sign'],
   'bound_mode':r.get('bound_mode','termwise'),'epsilon_ratio':str(F(r['epsilon'],r['grid'])),'budget':r['budget'],
   'counts':counts,'leaf_types':dict(kinds),'core_exclusion':r['core_exclusion'],'full_family_exclusion':r['full_family_exclusion'],'boundary_by_gap':by_gap})
  print('verified',path.name,counts,flush=True)
 best=[]
 for i in range(2):
  certified=[r for r in covers if r['index']==i and r['core_exclusion']]
  best.append(min(certified,key=lambda r:F(r['epsilon_ratio'])) if certified else None)
 for w in known:
  assert p.signature(w) not in full_certificates and p.signature(w[::-1]) not in full_certificates
 ledger={}
 for w in sorted(remaining):
  for oriented in (w,w[::-1]):
   signature=p.signature(oriented)
   if signature in full_certificates:
    ledger[w]={'canonical_word':w,'orientation_used':oriented,'tail':signature[0],'mean_sign':signature[1],
     'certificate_file':full_certificates[signature]};break
 with (OUT/'exclusion_ledger.jsonl').open('w') as f:
  for r in ledger.values():f.write(canonical_json(r)+'\n')
 rest=remaining-set(ledger);lower=previous['certified_realizations'];upper=previous['upper_bound_conditional_on_degree6_completeness']-2*len(ledger)
 assert upper-lower==2*len(rest)
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:
  for w in sorted(rest):f.write(w+'\n')
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));assert len(sextics)==2706
 tk=Counter(derivative_word(v) for w in known for v in (w,w[::-1]));tu=Counter(derivative_word(v) for w in rest for v in (w,w[::-1]));te=Counter(derivative_word(v) for w in ledger for v in (w,w[::-1]))
 families=[{'tail':tail,'certified_realizations':tk[tail],'new_realizations':0,'new_exclusions':te[tail],'unresolved':tu[tail],'status':'extends' if tk[tail] else 'unresolved' if tu[tail] else 'does_not_extend'} for tail in sextics]
 with (OUT/'derivative_families.tsv').open('w') as f:
  columns=list(families[0]);f.write('\t'.join(columns)+'\n')
  for r in families:f.write('\t'.join(str(r[k]) for k in columns)+'\n')
 target_status=json.loads((ROOT/'results/stage14/target_family_status.json').read_text())
 assert all(min(r['word'],r['word'][::-1]) not in ledger for r in target_status)
 (OUT/'target_family_status.json').write_text(json.dumps(target_status,indent=2)+'\n')
 import csv
 old_families={r['tail']:r for r in csv.DictReader((ROOT/'results/stage14/derivative_families.tsv').open(),delimiter='\t')}
 closed=[r['tail'] for r in families if old_families[r['tail']]['status']=='unresolved' and r['status']=='does_not_extend']
 assert sum(tk.values())==lower and sum(tu.values())==upper-lower and sum(te.values())==2*len(ledger)
 summary={
  'degree':7,'previous_lower_bound':previous['certified_realizations'],'previous_upper_bound':previous['upper_bound_conditional_on_degree6_completeness'],
  'certified_realizations':lower,'new_realizations':0,'newly_excluded_words':2*len(ledger),
  'upper_bound_conditional_on_degree6_completeness':upper,
  'unresolved_words':2*len(rest),'upper_bound_assumption':previous['upper_bound_assumption'],
  'derivative_tail_classification':dict(Counter(r['status'] for r in families)),'target_family':previous['target_family'],
  'selected_families':plan,'numerical_attempts':attempts,'positive_controls':len(controls),'covers':covers,
  'best_core_restrictions':best,'complete_classification':False,'newly_closed_derivative_families':closed,
  'audit_wall_seconds':round(time.monotonic()-start,3)}
 (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 print(json.dumps({k:summary[k] for k in ('certified_realizations','new_realizations','newly_excluded_words','unresolved_words','audit_wall_seconds')},indent=2))
if __name__=='__main__':main()
