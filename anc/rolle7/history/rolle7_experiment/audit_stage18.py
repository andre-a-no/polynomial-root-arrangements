"""Audit the finite selection, checked covers and exact residual accounting."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,gzip,json,hashlib
from rolle7.stage13_common import known_records
from rolle7.primitive import signature,constraints
from rolle7.words import derivative_word,validate_word
from rolle7.witnesses import verify_witness
from check_stage18 import FILES
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/stage18'
def key(w):
 t,s=signature(w);return min((t,s),(t[::-1],-s))
def signs(w):return [(-1)**w[i+1:].count('0') for i,c in enumerate(w) if c!='0']
def pair(tail):return [i for i,c in enumerate(tail) if c=='0'][2],[i for i,c in enumerate(tail) if c=='2'][0]
def main():
 previous=json.loads((ROOT/'results/stage17/summary.json').read_text());known=known_records()
 with gzip.open(ROOT/'results/stage17/unresolved_canonical.txt.gz','rt') as f:residual={line.strip() for line in f}
 assert len(residual)*2==previous['unresolved_words'];controls={};candidates=defaultdict(list)
 for w in sorted(known):
  k=key(w);v=w if signature(w)==k else w[::-1];p,n=pair(k[0]);z=signs(v)
  if z[p]==1 and z[n]==-1:controls.setdefault(k,w)
 for k,w in controls.items():verify_witness(w,known[w],7)
 for w in sorted(residual):
  k=key(w)
  if k in controls:continue
  v=w if signature(w)==k else w[::-1];p,n=pair(k[0]);z=signs(v)
  if z[p]==1 and z[n]==-1:candidates[k].append(w)
 ordered=sorted(candidates.items(),key=lambda x:(-len(x[1]),x[0]));extended=json.loads((OUT/'extended_plan.json').read_text());initial=json.loads((OUT/'plan.json').read_text());critical=json.loads((OUT/'critical_plan.json').read_text())
 assert len(candidates)==extended['all_eligible_classes'] and sum(map(len,candidates.values()))*2==extended['all_eligible_oriented_words'];assert len(extended['rows'])==64 and len(initial['rows'])==24
 for index,(row,(k,words)) in enumerate(zip(extended['rows'],ordered)):
  assert row['index']==index and (row['tail'],row['mean_sign'])==k and row['covered_words']==words and (row['positive_marker'],row['negative_marker'])==pair(k[0])
 assert initial['rows']==extended['rows'][:24]
 initial_records={r['index']:json.loads((OUT/'covers'/f"{r['index']:03}.json").read_text()) for r in initial['rows']}
 expected_indices=[i for i,r in sorted(initial_records.items()) if not r['complete']]+list(range(24,64));assert [r['index'] for r in critical['rows']]==expected_indices
 for row in critical['rows']:
  index=row['index'];assert all(row[k]==extended['rows'][index][k] for k in ('tail','mean_sign','positive_marker','negative_marker','covered_words'))
  assert row['budget']==(131071 if index<24 else 16383);assert row['previous_file']==(f'results/stage18/covers/{index:03}.json' if index<24 else None)
 checked=json.loads((OUT/'independent_check.json').read_text());fp=hashlib.sha256(b''.join((ROOT/f).read_bytes() for f in FILES+['check_stage18.py'])).hexdigest();assert checked['verifier_fingerprint']==fp
 paths=sorted((OUT/'covers').glob('*.json'))+sorted((OUT/'critical').glob('*.json'));assert len(paths)==len(initial['rows'])+len(critical['rows'])
 index_by_file={r['file']:r for r in checked['files']};assert set(index_by_file)=={str(p.relative_to(ROOT)) for p in paths}
 symbolic=json.loads((OUT/'independent_polynomials.json').read_text());assert symbolic['models']==64 and symbolic['polynomials_checked']==2688
 for r in symbolic['records']:
  payload=json.dumps([sorted(q.items()) for q in constraints(r['tail'],r['mean_sign'])],separators=(',',':')).encode();assert hashlib.sha256(payload).hexdigest()==r['sha256']
 ledger={};certificates=[];latest={};phase_stats={};counts=Counter();complete_indices=set()
 for phase,plan in [('covers',initial),('critical',critical)]:
  phase_stats[phase]={'trees':len(plan['rows']),'complete':0,'nodes':0,'new_oriented_exclusions':0}
  for row in plan['rows']:
   path=OUT/phase/f"{row['index']:03}.json";raw=path.read_bytes();r=json.loads(raw);name=str(path.relative_to(ROOT));proof=index_by_file[name]
   assert hashlib.sha256(raw).hexdigest()==proof['sha256'] and proof['complete']==r['complete'] and proof['open']==len(r['remaining_boxes'])
   assert all(row[k]==r[k] for k in ('tail','mean_sign','positive_marker','negative_marker','covered_words'))
   assert r['grid']==plan['grid'] and r['maxdepth']==row.get('maxdepth',plan['maxdepth']) and r['budget']==row.get('budget',plan['budget'])
   latest[r['index']]={'index':r['index'],'tail':r['tail'],'mean_sign':r['mean_sign'],'oriented_words':len(r['covered_words'])*2,'status':'excluded_condition' if r['complete'] else 'unresolved','phase':phase,'nodes':r['statistics']['nodes'],'open_leaves':len(r['remaining_boxes']),'file':name}
   phase_stats[phase]['nodes']+=r['statistics']['nodes']
   if not r['complete']:continue
   assert r['index'] not in complete_indices;complete_indices.add(r['index']);phase_stats[phase]['complete']+=1;counts.update(proof['counts'])
   certificates.append({'index':r['index'],'file':name,'sha256':proof['sha256'],'tail':r['tail'],'mean_sign':r['mean_sign'],'positive_marker':r['positive_marker'],'negative_marker':r['negative_marker'],'canonical_words':len(r['covered_words'])})
   for w in r['covered_words']:
    validate_word(w,7);assert w in residual and w not in known and w not in ledger and key(w)==(r['tail'],r['mean_sign']);v=w if signature(w)==key(w) else w[::-1];z=signs(v)
    assert z[r['positive_marker']]==1 and z[r['negative_marker']]==-1
    ledger[w]={'word':w,'certificate_index':r['index'],'file':name};phase_stats[phase]['new_oriented_exclusions']+=2
 remaining=residual-set(ledger);(OUT/'exclusion_ledger.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for w,r in sorted(ledger.items())))
 inventory=[]
 for index,(k,words) in enumerate(ordered):
  inventory.append({'index':index,'tail':k[0],'mean_sign':k[1],'positive_marker':pair(k[0])[0],'negative_marker':pair(k[0])[1],
   'input_oriented_words':2*len(words),'remaining_oriented_words':2*sum(w in remaining for w in words),
   'status':'excluded' if index in complete_indices else ('partial' if index<64 else 'not_searched')})
 (OUT/'all_candidate_conditions.json').write_text(json.dumps(inventory,indent=2)+'\n')
 (OUT/'known_pair_controls.json').write_text(json.dumps([{'tail':k[0],'mean_sign':k[1],'word':w} for k,w in sorted(controls.items())],separators=(',',':'))+'\n')
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:f.write(''.join(w+'\n' for w in sorted(remaining)))
 with gzip.open(OUT/'certificates_n7_new.jsonl.gz','wt') as f:pass
 (OUT/'certificate_index.json').write_text(json.dumps({'certificates':sorted(certificates,key=lambda r:r['index']),'oriented_exclusions':2*len(ledger)},indent=2)+'\n')
 with (OUT/'condition_status.tsv').open('w') as f:
  writer=csv.DictWriter(f,fieldnames=list(latest[0]),delimiter='\t');writer.writeheader();writer.writerows(latest[i] for i in sorted(latest))
 excluded=Counter();rest=Counter()
 for words,counter in ((ledger,excluded),(remaining,rest)):
  for w in words:counter[derivative_word(w)]+=1;counter[derivative_word(w[::-1])]+=1
 families=list(csv.DictReader((ROOT/'results/stage17/derivative_families.tsv').open(),delimiter='\t'));statuses=Counter();transitions=[]
 for row in families:
  tail=row['tail'];before=row['status'];row['certified_realizations']=int(row['certified_realizations']);row['new_realizations']=0;row['new_exclusions']=excluded[tail]
  assert int(row['unresolved'])-excluded[tail]==rest[tail];row['unresolved']=rest[tail];row['status']='extends' if row['certified_realizations'] else ('unresolved' if rest[tail] else 'does_not_extend');statuses[row['status']]+=1
  if before!=row['status']:transitions.append({'tail':tail,'before':before,'after':row['status']})
 with (OUT/'derivative_families.tsv').open('w') as f:
  writer=csv.DictWriter(f,fieldnames=list(families[0]),delimiter='\t');writer.writeheader();writer.writerows(families)
 summary={'stage':18,'date':'2026-11-21','previous_lower_bound':previous['certified_realizations'],'previous_upper_bound':previous['upper_bound_conditional_on_degree6_completeness'],
  'certified_realizations':previous['certified_realizations'],'new_realizations':0,'newly_excluded_words':len(ledger)*2,'unresolved_words':len(remaining)*2,
  'upper_bound_conditional_on_degree6_completeness':previous['upper_bound_conditional_on_degree6_completeness']-len(ledger)*2,'upper_bound_assumption':previous['upper_bound_assumption'],
  'eligible_conditions':len(candidates),'eligible_oriented_words':2*sum(map(len,candidates.values())),'selected_conditions':64,'selected_oriented_words':extended['selected_oriented_words'],
  'complete_condition_certificates':len(certificates),'partial_conditions':64-len(certificates),'verified_trees':len(paths),'verified_complete_leaf_counts':dict(counts),
  'known_pair_controls_checked':len(controls),'independent_polynomial_models':64,'independent_polynomial_conditions':2688,'phases':phase_stats,
  'derivative_family_statuses':dict(statuses),'derivative_family_transitions':transitions,'complete_classification':False}
 assert summary['certified_realizations']+summary['unresolved_words']==summary['upper_bound_conditional_on_degree6_completeness']
 (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
