"""Bind exact new certificates and witnesses to the inherited residual."""
from pathlib import Path
from collections import defaultdict,Counter
import json,gzip,csv,hashlib
from rolle7.stage13_common import known_records
from rolle7.primitive import signature
from rolle7.words import validate_word,derivative_word
from rolle7.witnesses import verify_witness
from rolle7.search import reflected
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/stage17'
def key(w):
 t,s=signature(w);return min((t,s),(t[::-1],-s))
def signs(w):return [(-1)**w[i+1:].count('0') for i,ch in enumerate(w) if ch!='0']
def main():
 baseline=json.loads((ROOT/'results/stage16/summary.json').read_text());known=known_records()
 with gzip.open(ROOT/'results/stage16/unresolved_canonical.txt.gz','rt') as f:residual={l.strip() for l in f}
 assert len(residual)*2==baseline['unresolved_words'];groups=defaultdict(list);resgroups=defaultdict(list)
 for w in sorted(known):
  k=key(w);v=w if signature(w)==k else w[::-1];groups[k].append((w,signs(v)))
 for w in residual:
  k=key(w);v=w if signature(w)==k else w[::-1];resgroups[k].append((w,signs(v)))
 plans=[('word_plan.json','word_attempts'),('missing_pairs_plan.json','missing_pair_attempts')];new={};checked_seeds=set();attempt_count=0;statuses=Counter()
 for filename,directory in plans:
  plan=json.loads((OUT/filename).read_text());paths=sorted((OUT/directory).glob('*.json'));assert len(paths)==len(plan['rows'])
  for row,path in zip(plan['rows'],paths):
   rec=json.loads(path.read_text());assert rec['index']==row['index'] and len(rec['attempts'])==len(row['seeds']);assert min(row['target'],row['target'][::-1]) in residual
   for seed in row['seeds']:
    w=seed['known_word'];assert seed['oriented_word'] in (w,w[::-1]);assert signature(seed['oriented_word'])==(row['tail'],row['mean_sign'])
    if w not in checked_seeds:verify_witness(w,known[w],7);checked_seeds.add(w)
   for a in rec['attempts']:attempt_count+=1;statuses[a['status']]+=1
   for v in rec['witnesses']:
    w=v['word'];assert w in residual and w==min(w,w[::-1]);verify_witness(w,v['certificate'],7);verify_witness(w[::-1],reflected(v['certificate']),7);new[w]=v
   if filename=='missing_pairs_plan.json':
    i,j=row['positive_marker'],row['negative_marker'];k=(row['tail'],row['mean_sign'])
    assert not any(z[i]==1 and z[j]==-1 for w,z in groups[k])
    covered=[]
    for w,z in resgroups[k]:
     if z[i]==1 and z[j]==-1:covered.append(w)
    assert set(covered)==set(row['covered_words'])
 initial=json.loads((OUT/'height_plan.json').read_text())['rows'];screen=json.loads((OUT/'missing_pairs_plan.json').read_text())['initial_pair_controls'];control_count=0
 for item in screen:
  if item['known_witness'] is None:continue
  row=initial[item['index']];w=item['known_witness'];assert key(w)==(row['tail'],row['mean_sign']);v=w if signature(w)==key(w) else w[::-1];sg=signs(v)
  assert sg[row['positive_marker']]==1 and sg[row['negative_marker']]==-1;verify_witness(w,known[w],7);control_count+=1
 boundary=json.loads((OUT/'boundary_certificates.json').read_text());check=json.loads((OUT/'boundary_independent_check.json').read_text())
 assert check['certificate_sha256']==hashlib.sha256((OUT/'boundary_certificates.json').read_bytes()).hexdigest();assert check['complete_classes']==len(boundary['records'])
 bc={(r['tail'],r['mean_sign']):r for r in boundary['records']};ledger={}
 for w in sorted(residual):
  if key(w) in bc:ledger[w]={'word':w,'kind':'local_circuit','signature':list(key(w)),'certificate_index':bc[key(w)]['index']}
 height_check=json.loads((OUT/'height_independent_check.json').read_text());complete=[]
 for item in height_check['records']:
  raw=(ROOT/item['file']).read_bytes();assert hashlib.sha256(raw).hexdigest()==item['sha256'];r=json.loads(raw);assert item['complete']==r['complete']
  if not r['complete']:continue
  complete.append(item['file']);k=(r['tail'],r['mean_sign']);p,n=r['positive_marker'],r['negative_marker']
  for w in r['covered_words']:
   assert w in residual and key(w)==k;v=w if signature(w)==k else w[::-1];sg=signs(v);assert sg[p]==1 and sg[n]==-1
   ledger.setdefault(w,{'word':w,'kind':'height_pair','signature':list(k),'positive_marker':p,'negative_marker':n,'file':item['file']})
 assert not set(new)&set(ledger);remaining=residual-set(new)-set(ledger)
 for w in ledger:validate_word(w,7)
 (OUT/'exclusion_ledger.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for w,r in sorted(ledger.items())))
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:f.write(''.join(w+'\n' for w in sorted(remaining)))
 with gzip.open(OUT/'certificates_n7_new.jsonl.gz','wt') as f:f.write(''.join(json.dumps(r,separators=(',',':'))+'\n' for w,r in sorted(new.items())))
 exclusions=Counter();realizations=Counter();rest=Counter()
 for words,counter in ((ledger,exclusions),(new,realizations),(remaining,rest)):
  for w in words:counter[derivative_word(w)]+=1;counter[derivative_word(w[::-1])]+=1
 families=list(csv.DictReader((ROOT/'results/stage16/derivative_families.tsv').open(),delimiter='\t'));statuses_family=Counter();transitions=[]
 for r in families:
  tail=r['tail'];old=r['status'];r['certified_realizations']=int(r['certified_realizations'])+realizations[tail];r['new_realizations']=realizations[tail];r['new_exclusions']=exclusions[tail]
  assert rest[tail]==int(r['unresolved'])-realizations[tail]-exclusions[tail];r['unresolved']=rest[tail]
  r['status']='extends' if r['certified_realizations'] else ('unresolved' if rest[tail] else 'does_not_extend');statuses_family[r['status']]+=1
  if old!=r['status']:transitions.append({'tail':tail,'before':old,'after':r['status']})
 with (OUT/'derivative_families.tsv').open('w') as f:
  writer=csv.DictWriter(f,fieldnames=list(families[0]),delimiter='\t');writer.writeheader();writer.writerows(families)
 summary={'stage':17,'previous_lower_bound':baseline['certified_realizations'],'previous_upper_bound':baseline['upper_bound_conditional_on_degree6_completeness'],
  'certified_realizations':baseline['certified_realizations']+2*len(new),'new_realizations':2*len(new),'newly_excluded_words':2*len(ledger),
  'upper_bound_conditional_on_degree6_completeness':baseline['upper_bound_conditional_on_degree6_completeness']-2*len(ledger),'unresolved_words':2*len(remaining),
  'upper_bound_assumption':baseline['upper_bound_assumption'],'closed_boundary_classes':len(boundary['records']),'closed_boundary_boxes':check['closed_boxes'],
  'boundary_exclusions':boundary['oriented_words'],'word_height_complete_covers':len(complete),'word_height_trees_checked':len(height_check['records']),
  'height_leaves_verified':sum(sum(r['height_leaves'].values()) for r in height_check['records']),
  'numerical_attempts':attempt_count,'numerical_statuses':dict(statuses),'seed_witnesses_checked':len(checked_seeds),'initial_pair_realization_controls_checked':control_count,
  'derivative_family_statuses':dict(statuses_family),'derivative_family_transitions':transitions,'complete_classification':False}
 assert summary['certified_realizations']+summary['unresolved_words']==summary['upper_bound_conditional_on_degree6_completeness']
 (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
