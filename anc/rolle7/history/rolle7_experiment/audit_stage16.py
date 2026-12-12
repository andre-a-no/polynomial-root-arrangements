"""Exact finite-pass, signature, proof, realization and reflection accounting."""
import json,gzip,csv,time,hashlib,concurrent.futures
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import prod
from rolle7 import ordered_root_batch as b,ordered_root_boxes as old,primitive as p
from rolle7.stage13_common import known_records,TAIL
from rolle7.words import derivative_word,validate_word
from rolle7.witnesses import verify_witness
from rolle7.search import reflected
from prepare_stage16 import key
from verify_stage16_tree import verify as independent_verify
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/stage16'
def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':'))
def verifier_fingerprint():
 files=['audit_stage16.py','verify_stage16_tree.py','verify_stage15_independent.py','rolle7/primitive.py','rolle7/words.py']
 return hashlib.sha256(b''.join(name.encode()+b'\0'+(ROOT/name).read_bytes() for name in files)).hexdigest()
def preserved(previous,current):
 if previous.get('kind')=='open':return
 if 'kind' in previous:assert previous==current;return
 assert previous['axis']==current['axis'];preserved(previous['left'],current['left']);preserved(previous['right'],current['right'])
def verify_record(pathname):
 path=ROOT/pathname;r=json.loads(path.read_text());start=time.monotonic()
 kinds,remaining=independent_verify(r,complete=r['full_family_exclusion'])
 counts={'closed':sum(kinds.values())-kinds.get('open',0)-kinds.get('boundary',0),'open':kinds.get('open',0),'boundary':kinds.get('boundary',0)}
 assert counts==r['verified_counts'] and canonical(remaining)==canonical(r['remaining_boxes'])
 assert r['statistics']['nodes']==2*sum(kinds.values())-1 and r['statistics']['nodes']<=r['budget']
 assert r['statistics']['splits']==sum(kinds.values())-1 and max((v['depth'] for v in remaining),default=0)<=r['maxdepth']
 for kind,n in kinds.items():assert r['statistics'].get(kind,0)==n
 complete=counts['open']==counts['boundary']==0;assert complete==r['full_family_exclusion']
 if r['source']:
  previous=json.loads((ROOT/r['source']).read_text());assert previous['index']==r['index'];preserved(previous['tree'],r['tree'])
 record={k:r[k] for k in ('index','tail','mean_sign','canonical_pairs','oriented_words','budget','verified_counts','full_family_exclusion','wall_seconds')}
 record.update(file=pathname,leaf_types=kinds,independent_complete_verification=complete,audit_seconds=round(time.monotonic()-start,3))
 b.classify.cache_clear();return record
def checked_record(pathname):
 path=ROOT/pathname;sha=hashlib.sha256(path.read_bytes()).hexdigest();fingerprint=verifier_fingerprint()
 directory=OUT/'proof_checks';directory.mkdir(exist_ok=True);target=directory/f'{path.parent.name}_{path.stem}.json'
 if target.exists():
  cached=json.loads(target.read_text())
  if cached['file_sha256']==sha and cached['verifier_sha256']==fingerprint and cached['record']['file']==pathname:return cached['record']
 record=verify_record(pathname);target.write_text(json.dumps({'file_sha256':sha,'verifier_sha256':fingerprint,'record':record},indent=2)+'\n');return record
def verify_probe(r,source,remaining_words,known):
 N=source['grid'];assert r['index']==source['index'] and r['tail']==source['tail'] and r['mean_sign']==source['mean_sign']
 candidates=sorted(source['remaining_boxes'],key=lambda v:(-prod(b-a for a,b in zip(*v['box'])),v['depth'],v['box']))[:128]
 assert r['candidate_box_limit']==128 and r['feasible_center_limit']==2
 assert len(r['attempts'])<=len(candidates);feasible=0;accepted=set();status=Counter()
 for i,a in enumerate(r['attempts']):
  assert a['ordinal']==i and a['box']==candidates[i]['box'];lo,hi=a['box'];roots=(0,)+tuple(x+y for x,y in zip(lo,hi))+(2*N,)
  gaps=tuple(y-x for x,y in zip(roots,roots[1:]));positive=all(old.polynomial_upper(q,gaps,gaps)>0 for q in old.conditions(r['tail'],r['mean_sign']))
  status[a['status']]+=1
  if a['status']=='necessary_polynomial_failed':assert not positive;continue
  assert positive;bounds=old.root_bounds(roots);order=old.order_indices(r['tail']);tail_ok=all(bounds[x][1]<bounds[y][0] for x,y in zip(order,order[1:]))
  if a['status']=='tail_not_certified_at_center':assert not tail_ok;continue
  assert a['status']=='exact_feasible_signature_center' and tail_ok and a['integer_critical_roots']==list(roots);feasible+=1;accepted.update(a['accepted_words'])
 assert feasible<=2 and (len(r['attempts'])==len(candidates) or feasible==2)
 witnesses={}
 for w in r['witnesses']:
  word=w['word'];assert word<word[::-1];verify_witness(word,w['certificate'],7);verify_witness(word[::-1],reflected(w['certificate']),7)
  assert word in remaining_words or word in known,('Realization conflicts with previous classification',word)
  assert key(word)==(r['tail'],r['mean_sign']);assert word in r['attempts'][w['source_box_ordinal']]['accepted_words'];witnesses[word]=w['certificate']
 assert set(witnesses)==accepted
 return witnesses,status,feasible
def main():
 started=time.monotonic();plan=json.loads((OUT/'plan.json').read_text());base=json.loads((ROOT/'results/stage15/summary.json').read_text())
 with gzip.open(ROOT/'results/stage15/unresolved_canonical.txt.gz','rt') as f:remaining=[l.strip() for l in f]
 assert len(remaining)==len(set(remaining))==162372 and all(w<w[::-1] for w in remaining);remaining=set(remaining)
 known=known_records();assert 2*len(known)==base['certified_realizations'];counts=Counter(key(w) for w in remaining);known_signatures={key(w) for w in known}
 expected=sorted(((k,n) for k,n in counts.items() if k not in known_signatures),key=lambda kv:(-kv[1],kv[0]))
 assert len(expected)==251 and sum(2*n for k,n in expected)==43408
 for i,((tail,sign),n) in enumerate(expected):
  row=plan['rows'][i];assert (row['index'],row['tail'],row['mean_sign'],row['canonical_pairs'],row['oriented_words'])==(i,tail,sign,n,2*n)
 controls=json.loads((OUT/'known_signature_controls.json').read_text());assert len(controls)==1434
 for row in controls:
  w=row['word'];assert w in known and key(w)==(row['tail'],row['mean_sign']);verify_witness(w,known[w],7);assert row['unresolved_oriented_words']==2*counts[key(w)]
 assert sum(r['unresolved_oriented_words'] for r in controls)==281336
 polynomial_check=json.loads((OUT/'independent_polynomials.json').read_text());assert polynomial_check['models']==251 and polynomial_check['polynomials_checked']==10542
 for row in polynomial_check['records']:
  source=plan['rows'][row['index']];assert (row['tail'],row['mean_sign'])==(source['tail'],source['mean_sign'])
  payload=json.dumps([sorted(q.items()) for q in p.constraints(row['tail'],row['mean_sign'])],separators=(',',':')).encode();assert hashlib.sha256(payload).hexdigest()==row['sha256']
 assert {x.name for x in (OUT/'initial').glob('*.json')}=={f'{i:03d}.json' for i in range(251)}
 initial={i:json.loads((OUT/'initial'/f'{i:03d}.json').read_text()) for i in range(251)};new={};probe_counts=Counter();probe_feasible=0;probe_rows=[]
 for phase in ('initial','refined','final'):
  sources=initial if phase=='initial' else {int(path.stem):json.loads(path.read_text()) for path in (OUT/phase).glob('*.json')}
  expected_probes={i for i,r in sources.items() if not r['full_family_exclusion']};paths=list((OUT/f'probes_{phase}').glob('*.json'));assert {int(path.stem) for path in paths}==expected_probes
  for path in sorted(paths):
   r=json.loads(path.read_text());witnesses,status,feasible=verify_probe(r,sources[r['index']],remaining,known);probe_counts.update(status);probe_feasible+=feasible
   for word,cert in witnesses.items():
    if word not in known:new.setdefault(word,{'word':word,'certificate':cert,'source_file':str(path.relative_to(ROOT))})
   probe_rows.append({'phase':phase,'index':r['index'],'attempts':len(r['attempts']),'feasible_centers':feasible,'accepted_words':len(witnesses)})
 first_realized={r['index'] for r in probe_rows if r['phase']=='initial' and r['accepted_words']}
 eligible=[r for i,r in initial.items() if not r['full_family_exclusion'] and i not in first_realized]
 mandatory=[i for i in plan['refinement_rule']['mandatory_indices'] if any(r['index']==i for r in eligible)]
 ranked=sorted((r for r in eligible if r['index'] not in mandatory),key=lambda r:(F(r['verified_counts']['open']+r['verified_counts']['boundary'],r['canonical_pairs']),r['index']))
 selected=mandatory+[r['index'] for r in ranked[:47]];refinement=json.loads((OUT/'refinement_plan.json').read_text());assert refinement['indices']==selected
 assert {int(p.stem) for p in (OUT/'refined').glob('*.json')}==set(selected)
 final_plan=json.loads((OUT/'final_plan.json').read_text());final_expected={}
 for i in selected:
  path=OUT/'refined'/f'{i:03d}.json';r=json.loads(path.read_text());pr=json.loads((OUT/'probes_refined'/path.name).read_text()) if not r['full_family_exclusion'] else None
  if r['full_family_exclusion'] or pr['witnesses']:continue
  terminal=all(v['depth']>=r['maxdepth'] or max(b-a for a,b in zip(*v['box']))<=1 for v in r['remaining_boxes'])
  final_expected[str(i)]={'reason':'depth_or_precision_limit' if terminal else 'node_budget_limit','grid':r['grid']*256 if terminal else r['grid'],'epsilon':0,'maxdepth':96 if terminal else 80,'budget':65535 if terminal else 262143,'resume_from':None if terminal else str(path.relative_to(ROOT)),'previous_file':str(path.relative_to(ROOT))}
 assert final_plan['jobs']==final_expected and set(final_plan['indices'])=={int(i) for i in final_expected}
 assert {int(p.stem) for p in (OUT/'final').glob('*.json')}==set(final_plan['indices'])
 files=[str(x.relative_to(ROOT)) for phase in ('initial','refined','final') for x in sorted((OUT/phase).glob('*.json'))]
 for name in files:
  r=json.loads((ROOT/name).read_text());source=plan['rows'][r['index']]
  assert all(r[k]==v for k,v in source.items())
  if '/final/' in name:
   parameter=final_expected[str(r['index'])];assert all(r[k]==parameter[k] for k in ('grid','epsilon','maxdepth','budget'));assert r['source']==parameter['resume_from']
  else:
   assert r['grid']==2**20 and r['epsilon']==0 and r['maxdepth']==64
   assert r['budget']==(8191 if '/initial/' in name else 65535)
 verified=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=8) as pool:
  futures=[pool.submit(checked_record,path) for path in files]
  for f in concurrent.futures.as_completed(futures):
   r=f.result();verified.append(r)
   if r['full_family_exclusion']:print('exact complete certificate',r['file'],r['verified_counts']['closed'],flush=True)
 verified.sort(key=lambda r:r['file']);complete={(r['tail'],r['mean_sign']):r for r in verified if r['full_family_exclusion']}
 assert not set(complete)&known_signatures and not any(key(w) in complete for w in new)
 ledger={w:{'canonical_word':w,'tail':key(w)[0],'mean_sign':key(w)[1],'certificate_file':complete[key(w)]['file']} for w in sorted(remaining) if key(w) in complete}
 rest=remaining-set(ledger)-set(new);lower=base['certified_realizations']+2*len(new);upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger);assert upper-lower==2*len(rest)
 with (OUT/'exclusion_ledger.jsonl').open('w') as f:
  for r in ledger.values():f.write(canonical(r)+'\n')
 with gzip.open(OUT/'certificates_n7_new.jsonl.gz','wt') as f:
  for w in sorted(new):f.write(canonical(new[w])+'\n')
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:
  for w in sorted(rest):f.write(w+'\n')
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(v) for w in set(known)|set(new) for v in (w,w[::-1]));tu=Counter(derivative_word(v) for w in rest for v in (w,w[::-1]));te=Counter(derivative_word(v) for w in ledger for v in (w,w[::-1]));tn=Counter(derivative_word(v) for w in new for v in (w,w[::-1]))
 assert len(sextics)==2706 and sum(tk.values())==lower and sum(tu.values())==upper-lower
 families=[{'tail':tail,'certified_realizations':tk[tail],'new_realizations':tn[tail],'new_exclusions':te[tail],'unresolved':tu[tail],'status':'extends' if tk[tail] else 'unresolved' if tu[tail] else 'does_not_extend'} for tail in sextics]
 with (OUT/'derivative_families.tsv').open('w') as f:
  columns=list(families[0]);f.write('\t'.join(columns)+'\n')
  for row in families:f.write('\t'.join(str(row[k]) for k in columns)+'\n')
 old_families={r['tail']:r for r in csv.DictReader((ROOT/'results/stage15/derivative_families.tsv').open(),delimiter='\t')}
 transitions=[{'tail':r['tail'],'previous':old_families[r['tail']]['status'],'current':r['status']} for r in families if old_families[r['tail']]['status']!=r['status']]
 previous_target=json.loads((ROOT/'results/stage15/target_family_status.json').read_text());target=[{'word':r['word'],'status':'realized' if min(r['word'],r['word'][::-1]) in new else 'excluded' if min(r['word'],r['word'][::-1]) in ledger else r['status']} for r in previous_target]
 assert len(target)==352;(OUT/'target_family_status.json').write_text(json.dumps(target,indent=2)+'\n')
 rank={'initial':0,'refined':1,'final':2};latest={}
 for r in verified:
  i=r['index'];phase=r['file'].split('/')[-2]
  if i not in latest or rank[phase]>rank[latest[i]['file'].split('/')[-2]]:latest[i]=r
 summary={'degree':7,'previous_lower_bound':base['certified_realizations'],'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],
  'certified_realizations':lower,'new_realizations':2*len(new),'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(rest),
  'upper_bound_assumption':base['upper_bound_assumption'],'initial_systems':251,'refined_systems':len(selected),'final_limit_diagnostic_systems':len(final_expected),'complete_signature_certificates':len(complete),
  'candidate_words':43408,'words_with_existing_realized_signature':281336,'existing_realization_controls_checked':1434,
  'new_realized_signatures':len({key(w) for w in new}),'probe_status_counts':dict(probe_counts),'exact_feasible_centers':probe_feasible,'probe_systems':probe_rows,
  'verified_covers':verified,'latest_covers':[latest[i] for i in range(251)],'derivative_tail_classification':dict(Counter(r['status'] for r in families)),
  'family_transitions':transitions,'target_family':{'tail':TAIL,'words':352,'statuses':dict(Counter(r['status'] for r in target)),'fully_classified':all(r['status']!='unresolved' for r in target)},
  'complete_classification':False,'audit_wall_seconds':round(time.monotonic()-started,3)}
 (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k not in ('probe_systems','verified_covers','latest_covers','family_transitions')},indent=2),flush=True)
if __name__=='__main__':main()
