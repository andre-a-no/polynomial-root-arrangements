"""Append the exact compact critical-root pilot to the main stage-14 audit."""
import json,gzip
from collections import Counter
from .stage13_common import ROOT,known_records
from . import primitive as p,square_cone as sq
from .words import derivative_word
OUT=ROOT/'results/stage14';OLD=ROOT/'results/stage13'

def main():
 summary=json.loads((OUT/'summary_before_tail.json').read_text());plan=json.loads((OUT/'tail_square_plan.json').read_text())
 with gzip.open(OLD/'unresolved_canonical.txt.gz','rt') as f:words=[l.strip() for l in f]
 oldledger={}
 with gzip.open(OUT/'exclusion_ledger.tsv.gz','rt') as f:
  next(f)
  for line in f:
   w,method,model,reference=line.strip().split('\t')
   if method!='tail_squares':oldledger[w]=(method,model,reference)
 assert len(oldledger)*2==summary['newly_excluded_words']
 new={}
 with gzip.open(OUT/'certificates_n7_new.jsonl.gz','rt') as f:
  for l in f:r=json.loads(l);new[r['word']]=r['certificate']
 known=known_records();bad={};statuses=Counter();rounds=cuts=0
 counts=Counter(p.signature(v) for w in words for v in (w,w[::-1]))
 known_signatures={p.signature(v) for w in known for v in (w,w[::-1])}
 for index,source in enumerate(plan['rows']):
  assert source['index']==index and counts[(source['tail'],source['mean_sign'])]==source['remaining_words'] and (source['tail'],source['mean_sign']) not in known_signatures
  assert (OUT/f'tail_squares_{index}.log').read_text().splitlines()[-1].startswith('done')
  ref=f'results/stage14/tail_squares_{index}.json';row=json.loads((ROOT/ref).read_text());assert all(row[k]==v for k,v in source.items()) and len(row['history'])<=12
  rounds+=len(row['history']);cuts+=sum(h.get('new_cuts',0) for h in row['history']);statuses.update(h['solver_status'] for h in row['history'])
  if 'certificate' in row:
   sq.verify([],p.constraints(source['tail'],source['mean_sign']),5,row['certificate']);bad[(source['tail'],source['mean_sign'])]=(ref,row['certificate'])
 ledger=dict(oldledger);examples=[]
 for w in words:
  match=[(sig,bad[sig],v) for v in (w,w[::-1]) for sig in [p.signature(v)] if sig in bad]
  if not match:continue
  sig,(ref,certificate),orientation=min(match)
  # Bind the tail and the sign at the unique sixth-derivative root separately.
  assert derivative_word(orientation)==sig[0]
  assert (-1)**orientation[orientation.index('6')+1:].count('0')==sig[1]
  if w not in ledger:ledger[w]=('tail_squares','critical_roots',ref);examples.append({'word':w,'reflection':w[::-1],'oriented_word':orientation,'tail':sig[0],'mean_sign':sig[1],'source_reference':ref,'certificate':certificate})
 assert not set(new)&set(ledger)
 remaining=set(words)-set(new)-set(ledger);base=json.loads((OLD/'summary.json').read_text());lower=base['certified_realizations']+2*len(new);upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger);assert upper-lower==2*len(remaining)
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:
  for w in sorted(remaining):f.write(w+'\n')
 with gzip.open(OUT/'exclusion_ledger.tsv.gz','wt') as f:
  f.write('canonical_word\tmethod\tmodel\tcertificate_reference\n')
  for w,(method,model,ref) in sorted(ledger.items()):f.write('\t'.join((w,method,model,ref))+'\n')
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(v) for w in set(known)|set(new) for v in (w,w[::-1]));tu=Counter(derivative_word(v) for w in remaining for v in (w,w[::-1]));te=Counter(derivative_word(v) for w in ledger for v in (w,w[::-1]));tn=Counter(derivative_word(v) for w in new for v in (w,w[::-1]))
 families=[{'tail':tail,'certified_realizations':tk[tail],'new_realizations':tn[tail],'new_exclusions':te[tail],'unresolved':tu[tail],'status':'extends' if tk[tail] else 'unresolved' if tu[tail] else 'does_not_extend'} for tail in sextics]
 with (OUT/'derivative_families.tsv').open('w') as f:
  columns=list(families[0]);f.write('\t'.join(columns)+'\n')
  for row in families:f.write('\t'.join(str(row[k]) for k in columns)+'\n')
 family=json.loads((OLD/'family_words.json').read_text());target_status=[{'word':w,'status':'realized' if min(w,w[::-1]) in new else 'excluded' if min(w,w[::-1]) in ledger else 'unresolved'} for w in family];(OUT/'target_family_status.json').write_text(json.dumps(target_status,indent=2)+'\n')
 summary.update(certified_realizations=lower,upper_bound_conditional_on_degree6_completeness=upper,newly_excluded_words=2*len(ledger),unresolved_words=2*len(remaining))
 summary['certificates_checked_by_method']['tail_squares']=len(bad);summary['new_exclusions_by_method']['tail_squares']=2*(len(ledger)-len(oldledger))
 summary['tracks']['tail_squares']={k:v for k,v in plan.items() if k!='rows'}|{'systems':len(plan['rows']),'rows':plan['rows'],'lp_rounds':rounds,'proposed_square_cuts':cuts,'solver_status_counts':dict(statuses),'certificates':len(bad),'complete_finite_pass':True}
 summary['target_family']['statuses']=dict(Counter(r['status'] for r in target_status));summary['target_family']['fully_classified']=not any(r['status']=='unresolved' for r in target_status);summary['derivative_tail_classification']=dict(Counter(r['status'] for r in families))
 summary['newly_closed_derivative_families']=[r['tail'] for r in families if r['unresolved']==0 and r['new_exclusions']]
 if examples:(OUT/'example_exclusion.json').write_text(json.dumps(examples[0],indent=2)+'\n')
 (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:summary[k] for k in ('certified_realizations','upper_bound_conditional_on_degree6_completeness','newly_excluded_words','unresolved_words','newly_closed_derivative_families')},indent=2),flush=True)
if __name__=='__main__':main()
