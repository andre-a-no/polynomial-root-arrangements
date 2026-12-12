"""Exact audit of five finite tracks; no optimization is run here."""
import time,argparse
from collections import Counter,defaultdict
from .stage12_common import *
from . import multinode as m,multinode_confluent as c,three_markers as three,certificate_transfer as tr,refined_cover as rc
from . import extrema_marker as one,all_marker_pairs as ap,anchor_model as am
from .words import derivative_word
from .witnesses import verify_witness
from .search import reflected
def wait_done(paths,wait):
 if not wait:return
 start=time.monotonic()
 while not all(p.exists() and p.read_text().splitlines() and p.read_text().splitlines()[-1].startswith('done') for p in paths):
  if time.monotonic()-start>10800:raise TimeoutError(str(paths))
  time.sleep(2)
def read_rows(path):
 for i,line in enumerate(path.read_text().splitlines()):yield str(path.relative_to(ROOT))+':'+str(i),json.loads(line)
def sig(mode,w,independent=False):
 if mode=='three':return three.signatures(w,independent)
 if mode=='two' and independent:return ap.signatures_independent(w,pairs=ap.PAIRS)
 return signatures(mode,w)
def balanced(groups,limit):
 quota=dict.fromkeys(sorted(groups),0)
 while sum(quota.values())<min(limit,sum(map(len,groups.values()))):
  for k in quota:
   if quota[k]<len(groups[k]):quota[k]+=1
   if sum(quota.values())==min(limit,sum(map(len,groups.values()))):break
 return sorted({groups[k][i*(len(groups[k])-1)//max(1,n-1)] for k,n in quota.items() for i in range(n)})
def main(wait=False):
 start=time.monotonic();base=json.loads((ROOT/'results/stage11/summary.json').read_text());known=known_records();words=residual();wordset=set(words)
 assert len(words)==len(wordset)==163010 and len(known)*2==104562
 keys={};controls={};counts={};old={'one':{},'two':{}}
 for ref,row in old_rows():
  if row['degree']>=4:
   k=freeze(row['mode'],row['key']);previous=old[row['mode']].get(k)
   if previous is None or row['status'] in(0,2):old[row['mode']][k]=row['status']
 selections={};inventory={}
 for mode in ('one','two','three'):
  controls[mode]={k for w in known for k in sig(mode,w)};counts[mode]=Counter(k for w in words for k in sig(mode,w))
  f=three.freeze if mode=='three' else lambda k:freeze(mode,k)
  expected=sorted(set(counts[mode])-controls[mode],key=lambda k:((three.geometry_key(k) if mode=='three' else geometry(mode,k)),k))
  keys[mode]=[f(k) for k in json.loads((OUT/(mode+'_keys.json')).read_text())];assert keys[mode]==expected
  assert json.loads((OUT/(mode+'_coverages.json')).read_text())==[counts[mode][k] for k in expected]
  inventory[mode]={'all_keys':len(counts[mode]),'unknown_keys':len(expected),'known_keys':len(set(counts[mode])&controls[mode])}
  if mode!='three':
   fresh=[i for i,k in enumerate(expected) if k not in old[mode]];retry=[i for i,k in enumerate(expected) if k in old[mode] and old[mode][k] not in(0,2)]
   for name,indices in [('fresh',fresh),('retry',retry)]:assert indices==json.loads((OUT/(mode+'_'+name+'_indices.json')).read_text())
   selections[mode]=(set(fresh),set(retry))
  print('Inventory verified',mode,len(expected),flush=True)
 groups=defaultdict(list)
 for i,k in enumerate(keys['two']):groups[ap.family(k)].append(i)
 assert balanced(groups,1024)==json.loads((OUT/'confluent_two_indices.json').read_text())
 groups=defaultdict(list)
 for i,k in enumerate(keys['three']):groups[tuple(v[:2] for v in k[2])].append(i)
 triple=balanced(groups,768);assert triple==json.loads((OUT/'three_d4_indices.json').read_text())
 assert [triple[j*(len(triple)-1)//127] for j in range(128)]==json.loads((OUT/'three_d5_indices.json').read_text())
 assert json.loads((OUT/'three_d5_indices.json').read_text())[::2]==json.loads((OUT/'three_primal_deep_indices.json').read_text())
 bad={mode:{} for mode in keys};checked=Counter();new_conditions=Counter();outcomes={};methods=['transfer','remaining_pairs','confluent_one_d4','confluent_two_d4','three_d4','three_d5','three_primal_d4','three_primal_deep_d4','covers']
 def add(mode,key,row,ref,method):
  assert key not in controls[mode];checked[method]+=1
  old=bad[mode].get(key);candidate=(methods.index(method),method,ref)
  if old is None or candidate<old:bad[mode][key]=candidate
 plan=json.loads((OUT/'pair_search_configuration.json').read_text());wait_done([OUT/f'pairs_{i}.log' for i in range(plan['workers'])],wait)
 source_groups=tr.sources();pool={template['reference']:template for group in source_groups.values() for template in group}
 if (OUT/'transfer_templates.json').exists():
  loaded=tr.load_templates(OUT/'transfer_templates.json')
  assert set(loaded)==set(source_groups)
  for group,templates in source_groups.items():
   assert len(templates)==len(loaded[group])
   for original,cached in zip(templates,loaded[group]):
    assert {**original,'terms':tuple(original['terms'])}==cached
 seen={'one':set(),'two':set()};status=Counter();transferred=Counter();attempted=Counter();solver_counts=Counter();cache_hits=0
 schedule=json.loads((OUT/'pair_solver_schedule.json').read_text());dual={mode:set(v) for mode,v in schedule['dual_indices'].items()}
 for worker in range(plan['workers']):
  for ref,row in read_rows(OUT/f'pairs_{worker}.jsonl'):
   mode=row['mode'];index=row['index'];key=freeze(mode,row['key']);assert index not in seen[mode] and key==keys[mode][index] and index%plan['workers']==worker;seen[mode].add(index)
   fresh,retry=selections[mode]
   assert row.get('solver','dual')==('dual' if index in dual[mode] else 'primal_cache')
   if row['type']=='transfer':
    source=pool[row['source_reference']];cert,_=tr.transfer(*m.constraints(mode,key,original=True),c.nv(mode),[source]);assert cert==row['certificate']
    m.verify(mode,key,cert);assert row['lp_seconds']==0 and row['status'] is None;transferred[mode]+=1;add(mode,key,row,ref,'transfer')
   elif mode=='two' and index in fresh|retry:
    assert row['type'] in ('certificate','attempt') and row['lp_seconds']==(.2 if index in fresh else .6);status[row['status']]+=1;attempted['fresh' if index in fresh else 'retry']+=1;solver_counts[row.get('solver','dual')]+=1
    if row.get('cached_exact_feasible'):assert row['status']==2 and row['type']=='attempt';cache_hits+=1
    if row['type']=='certificate':assert row['status']==0; m.verify(mode,key,row['certificate']);add(mode,key,row,ref,'remaining_pairs')
    else:assert row['status']!=0 and 'certificate' not in row
   else:assert row['type']=='not_transferred' and row['status'] is None and 'certificate' not in row
 for mode in seen:assert seen[mode]==set(range(len(keys[mode])))
 outcomes['transfer']={'source_records':len(pool),'targets':{mode:len(v) for mode,v in seen.items()},'certificate_records':dict(transferred),'complete_finite_pass':True}
 outcomes['remaining_pairs']={'fresh_keys':len(selections['two'][0]),'retry_keys':len(selections['two'][1]),'processed_without_transfer':dict(attempted),'solver_counts':dict(solver_counts),'exact_feasible_cache_hits':cache_hits,'status_counts':dict(status),'complete_finite_pass':True}
 print('Transfer and remaining-pair identities verified',dict(checked),flush=True)
 for plan in json.loads((OUT/'experimental_configuration.json').read_text()):
  prefix=plan['prefix'];mode=plan['mode'];expected=set(json.loads((OUT/plan['indices']).read_text())) if plan['indices'] else set(range(len(keys[mode])));seen=set();status=Counter()
  wait_done([OUT/f'{prefix}_{i}.log' for i in range(plan['workers'])],wait)
  for worker in range(plan['workers']):
   for ref,row in read_rows(OUT/f'{prefix}_{worker}.jsonl'):
    index=row['index'];key=three.freeze(row['key']) if mode=='three' else freeze(mode,row['key']);assert index in expected and index not in seen and key==keys[mode][index] and row['mode']==mode and row['degree']==plan['degree'] and row['lp_seconds']==plan['seconds'];seen.add(index);status[row['status']]+=1
    assert row.get('solver','dual')==('primal' if plan.get('primal') else 'dual')
    if row['type']=='certificate':
     assert row['status']==0;c.verify(mode,key,row['certificate']);add(mode,key,row,ref,prefix)
     if mode!='three':
      E,B=m.constraints(mode,key,original=True)
      new_conditions[prefix]+=any((kind=='E' and index>=len(E)) or (kind=='B' and index>len(B)) for kind,index,mon,w in row['certificate']['terms'])
    else:assert row['status']!=0 and 'certificate' not in row
  assert seen==expected;outcomes[prefix]=dict(plan,done=len(seen),status_counts=dict(status),complete_finite_pass=True)
  print('New-condition pass verified',prefix,len(seen),checked[prefix],flush=True)
 wait_done([OUT/'covers.log'],wait);cover_indices=json.loads((OUT/'cover_indices.json').read_text());seen=set();partial=0
 feasible=set()
 for worker in range(2):
  for ref,row in read_rows(OUT/f'confluent_one_d4_{worker}.jsonl'):
   if row['status']==2 and keys['one'][row['index']] not in bad['one']:feasible.add(row['index'])
 expected_covers=sorted(sorted(feasible,key=lambda i:(-counts['one'][keys['one'][i]],i))[:64]);assert cover_indices==expected_covers
 for ref,row in read_rows(OUT/'covers.jsonl'):
  index=row['index'];key=freeze('one',row['key']);assert index in cover_indices and index not in seen and key==keys['one'][index];seen.add(index)
  if row['type']=='certificate':rc.verify('one',key,row['tree']);add('one',key,row,ref,'covers')
  else:
   assert row['type']=='incomplete' and 'tree' not in row
   for leaf in row['closed_branch_diagnostics']:
    E,B=c.constraints('one',key,original=True);nv=c.nv('one')
    for branch in leaf['path']:
     E=rc.transform(E,nv,0,nv-1,(1,1),branch);B=rc.transform(B,nv,0,nv-1,(1,1),branch);nv-=branch=='equal'
    rc.pc.verify(E,B,nv,leaf['identity']);partial+=1
 assert seen==set(cover_indices);outcomes['covers']={'attempted':len(seen),'complete_certificates':checked['covers'],'closed_leaves_in_incomplete_covers':partial,'complete_finite_pass':True}
 # Every newly realized word needs its own integer interval certificate.
 target_rows=json.loads((OUT/'witness_targets.json').read_text());wplan=json.loads((OUT/'witness_search_configuration.json').read_text());seen=set();proposals=set();new={}
 expected_targets=set()
 for source in known:
  for j in range(27):
   swapped=source[:j]+source[j+1]+source[j]+source[j+2:];target=min(swapped,swapped[::-1])
   if target in wordset:expected_targets.add(target)
 assert len(target_rows)==len(expected_targets)==86197 and {r['target'] for r in target_rows}==expected_targets
 for plan in wplan['passes']:
  prefix=plan['prefix'];logs=[OUT/(f'witnesses_{i}.log' if prefix=='witness' else f'{prefix}_{i}.log') for i in range(plan['workers'])];wait_done(logs,wait)
  for worker in range(plan['workers']):
   for ref,row in read_rows(OUT/f'{prefix}_attempts_{worker}.jsonl'):
    i=row['index'];target=target_rows[i];assert i not in seen and plan['start']<=i<plan['stop'] and row['target']==target['target'];seen.add(i)
    assert target['target'] in wordset and target['source_word'] in known
    source=target['source_word'];neighbors={min(v,v[::-1]) for j in range(27) for v in [source[:j]+source[j+1]+source[j]+source[j+2:]]};assert target['target'] in neighbors
    if 'certified_word' in row:proposals.add(row['certified_word'])
   for ref,row in read_rows(OUT/f'{prefix}es_{worker}.jsonl'):
    w=row['word'];cert=row['certificate'];assert w in wordset and w not in known and w<w[::-1];verify_witness(w,cert,7);verify_witness(w[::-1],reflected(cert),7);new.setdefault(w,cert)
 assert seen==set(range(len(target_rows))) and set(new)<=proposals
 outcomes['realizations']={'targets_attempted':len(seen),'new_certified_words':2*len(new),'complete_finite_pass':True}
 print('Witnesses verified',len(new)*2,flush=True)
 ledger={};by_method=Counter();by_model=Counter()
 for w in words:
  matches=[]
  for mode in keys:matches.extend((bad[mode][key],mode,key) for key in sig(mode,w) if key in bad[mode])
  if not matches:continue
  (priority,method,reference),mode,key=min(matches)
  assert key in set(sig(mode,w,True)) and key in set(sig(mode,w[::-1],True));ledger[w]=(method,mode,key,reference);by_method[method]+=2;by_model[mode]+=2
 assert not set(new)&set(ledger),'Realization/exclusion conflict'
 remaining=wordset-set(new)-set(ledger);lower=base['certified_realizations']+2*len(new);upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger);assert upper-lower==2*len(remaining)
 with gzip.open(OUT/'certificates_n7_new.jsonl.gz','wt') as f:
  for w,cert in sorted(new.items()):f.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:
  for w in sorted(remaining):f.write(w+'\n')
 with gzip.open(OUT/'exclusion_ledger.tsv.gz','wt') as f:
  f.write('canonical_word\tmethod\tmodel\tcertificate_file_and_zero_based_line\n')
  for w,(method,mode,key,ref) in sorted(ledger.items()):f.write('\t'.join((w,method,mode,ref))+'\n')
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(v) for w in set(known)|set(new) for v in (w,w[::-1]));tu=Counter(derivative_word(v) for w in remaining for v in (w,w[::-1]));te=Counter(derivative_word(v) for w in ledger for v in (w,w[::-1]));tn=Counter(derivative_word(v) for w in new for v in (w,w[::-1]))
 assert len(sextics)==2706 and (set(tk)|set(tu)|set(te)|set(tn))<=set(sextics)
 assert sum(tk.values())==lower and sum(tu.values())==upper-lower and sum(te.values())==2*len(ledger) and sum(tn.values())==2*len(new)
 families=[]
 for tail in sextics:families.append({'tail':tail,'certified_realizations':tk[tail],'new_realizations':tn[tail],'new_exclusions':te[tail],'unresolved':tu[tail],'status':'extends' if tk[tail] else 'unresolved' if tu[tail] else 'does_not_extend'})
 with (OUT/'derivative_families.tsv').open('w') as f:
  columns=list(families[0]);f.write('\t'.join(columns)+'\n')
  for row in families:f.write('\t'.join(str(row[k]) for k in columns)+'\n')
 priorities=sorted((r for r in families if r['unresolved']),key=lambda r:(bool(r['certified_realizations']),-r['unresolved'],r['tail']));(OUT/'residual_priorities.json').write_text(json.dumps(priorities,indent=2)+'\n')
 result={'degree':7,'previous_lower_bound':base['certified_realizations'],'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':2*len(new),'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(remaining),'certificates_checked_by_method':dict(checked),'new_exclusions_by_method':dict(by_method),'new_exclusions_by_model':dict(by_model),'certificates_using_new_conditions':dict(new_conditions),'inventories':inventory,'tracks':outcomes,'derivative_tail_classification':dict(Counter(r['status'] for r in families)),'complete_classification':False,'upper_bound_assumption':base['upper_bound_assumption'],'audit_wall_seconds':time.monotonic()-start}
 if ledger:
  w=min(ledger);method,mode,key,ref=ledger[w];filename,line=ref.rsplit(':',1);row=json.loads((ROOT/filename).read_text().splitlines()[int(line)])
  example={'word':w,'reflection':w[::-1],'method':method,'mode':mode,'key':key,'source_reference':ref,'tree':row.get('tree'),'certificate':row.get('certificate')};(OUT/'example_exclusion.json').write_text(json.dumps(example,indent=2)+'\n')
 (OUT/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--wait',action='store_true');a=p.parse_args();main(a.wait)
