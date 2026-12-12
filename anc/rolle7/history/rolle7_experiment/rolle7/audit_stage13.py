"""Replay every accepted exact proof and rebuild the finite stage-13 ledger.

No numerical optimization is run. Failed proposal searches are merely logged;
only exact identities, complete covers and interval witnesses change bounds.
"""
import time
from collections import Counter,defaultdict
from .stage13_common import *
from . import multinode as m,multinode_confluent as c,certificate_transfer as tr
from . import product_cone as products,deep_product_cover as cover
from . import all_marker_pairs as ap,polynomial_cone as pc
from .words import derivative_word
from .witnesses import verify_witness
from .search import reflected

def read_rows(path):
 for i,line in enumerate(path.read_text().splitlines()):
  yield str(path.relative_to(ROOT))+':'+str(i),json.loads(line)

def leaves(tree,path=()):
 if 'certificate' in tree or 'open' in tree:yield path,tree
 else:
  for b in ('equal','above','below'):yield from leaves(tree[b],path+(b,))

def kept(old,new):
 if 'certificate' in old:assert old==new;return 1
 if 'open' in old:return 0
 assert all(old[k]==new[k] for k in ('i','j','ratio'))
 return sum(kept(old[b],new[b]) for b in ('equal','above','below'))

def main():
 start=time.monotonic();base=json.loads((ROOT/'results/stage12/summary.json').read_text())
 known=known_records();words=residual();wordset=set(words);plan=json.loads((OUT/'configuration.json').read_text())
 assert len(words)==len(wordset)==162434 and len(known)==52323
 family=sorted(v for w in words for v in (w,w[::-1]) if derivative_word(v)==TAIL)
 assert family==json.loads((OUT/'family_words.json').read_text()) and len(family)==352
 keys={};controls={};counts={};selections={};memberships={};inventory={}
 for mode in ('one','two'):
  controls[mode]={k for w in known for k in signatures(mode,w)}
  counts[mode]=Counter(k for w in words for k in signatures(mode,w))
  expected=sorted(set(counts[mode])-controls[mode],key=lambda k:(geometry(mode,k),k))
  keys[mode]=[freeze(mode,k) for k in json.loads((OUT/(mode+'_keys.json')).read_text())]
  assert expected==keys[mode]
  assert json.loads((OUT/(mode+'_coverages.json')).read_text())==[counts[mode][k] for k in expected]
  members=defaultdict(list)
  for i,w in enumerate(family):
   for k in signatures(mode,w):
    if k not in controls[mode]:members[k].append(i)
  rows=[{'index':i,'members':members[k]} for i,k in enumerate(keys[mode]) if k in members]
  assert rows==json.loads((OUT/(mode+'_family_keys.json')).read_text());memberships[mode]={r['index']:set(r['members']) for r in rows}
  selected=[];used=set();uncovered=[];rounds=[]
  for rnd in range(3):
   remaining=set(range(len(family)));current=[]
   while remaining:
    candidates=[r for r in rows if r['index'] not in used and remaining.intersection(r['members'])]
    if not candidates:break
    best=min(candidates,key=lambda r:(-len(remaining.intersection(r['members'])),r['index']))
    selected.append(best['index']);current.append(best['index']);used.add(best['index']);remaining.difference_update(best['members'])
   uncovered.append(sorted(remaining));rounds.append(current)
  assert selected==json.loads((OUT/(mode+'_family_selected.json')).read_text())
  assert uncovered==json.loads((OUT/(mode+'_family_uncovered.json')).read_text())
  selections[mode]=selected
  inventory[mode]={'unknown_keys':len(expected),'all_keys':len(counts[mode]),'known_keys':len(set(counts[mode])&controls[mode]),'family_keys':len(rows),'selected_keys':len(selected),'greedy_rounds':rounds,'uncovered_per_round':list(map(len,uncovered))}
  print('Inventory and greedy selection verified',mode,inventory[mode]['unknown_keys'],flush=True)
 # Reconstruct the immutable source templates rather than trusting their cache.
 source_pool=defaultdict(list)
 for ref,row,kind in sorted(new_sources(),key=lambda v:(v[1]['mode'],geometry(v[1]['mode'],freeze(v[1]['mode'],v[1]['key'])),v[0])):
  mode=row['mode'];key=freeze(mode,row['key']);E,B=(c if kind=='confluent' else m).constraints(mode,key,original=True)
  pc.verify(E,B,c.nv(mode),row['certificate']);terms=[];requiredE=set();requiredB=set()
  for tag,index,mon,weight in row['certificate']['terms']:
   q=tr.tag(E[index] if tag=='E' else ({(0,)*c.nv(mode):1} if index==0 else B[index-1]));terms.append((tag,q,tuple(mon),weight))
   if tag=='E':requiredE.add(min(q,tr.negative(q)))
   elif index:requiredB.add(q)
  source_pool[(mode,geometry(mode,key))].append({'reference':ref,'degree':row['certificate']['degree'],'terms':tuple(terms),'E':requiredE,'B':requiredB})
 cached=tr.load_templates(OUT/'transfer_templates.json');assert cached==source_pool
 pool={v['reference']:v for group in source_pool.values() for v in group};assert len(pool)==63
 bad={'one':{},'two':{}};checked=Counter();tracks={};methods=['transfer','covers','family_products','long_family_products']
 def add(mode,key,ref,method):
  assert key not in controls[mode];checked[method]+=1
  candidate=(methods.index(method),method,ref)
  if key not in bad[mode] or candidate<bad[mode][key]:bad[mode][key]=candidate
 seen={'one':set(),'two':set()};statuses=Counter()
 for worker in range(plan['transfer_workers']):
  assert (OUT/f'transfer_{worker}.log').read_text().splitlines()[-1].startswith('done')
  for ref,row in read_rows(OUT/f'transfer_{worker}.jsonl'):
   mode=row['mode'];index=row['index'];key=freeze(mode,row['key']);assert index not in seen[mode] and index%plan['transfer_workers']==worker and key==keys[mode][index];seen[mode].add(index);statuses[row['status']]+=1
   if row['status']=='transferred':
    source=pool[row['source_reference']];cert,source_ref=tr.transfer(*c.constraints(mode,key,original=True),c.nv(mode),[source])
    assert cert==row['certificate'] and source_ref==row['source_reference'];c.verify(mode,key,cert);add(mode,key,ref,'transfer')
   else:assert row['status'] in ('no_source_geometry','equalities_mismatch','inequalities_mismatch') and 'certificate' not in row
 for mode in seen:assert seen[mode]==set(range(len(keys[mode])))
 tracks['transfer']={'source_records':len(pool),'targets':{mode:len(v) for mode,v in seen.items()},'status_counts':dict(statuses),'certificates':checked['transfer'],'complete_finite_pass':True}
 print('Transfers verified',dict(checked),flush=True)
 # Partial covers can contribute only when every branch is closed.
 old=[r for _,r in read_rows(ROOT/'results/stage12/covers.jsonl') if r.get('closed_branch_diagnostics')]
 assert old==json.loads((OUT/'cover_sources.json').read_text()) and len(old)==9
 current={};seed_total=0
 for worker in range(plan['cover_workers']):
  assert (OUT/f'covers_{worker}.log').read_text().splitlines()[-1].startswith('done')
  for ref,row in read_rows(OUT/f'covers_{worker}.jsonl'):
   ordinal=row['ordinal'];assert ordinal not in current and ordinal%plan['cover_workers']==worker
   assert row['key']==old[ordinal]['key'] and row['stage12_index']==old[ordinal]['index']
   key=freeze('one',row['key']);closed,opened=cover.verify_partial(*c.constraints('one',key,original=True),6,row['tree']);st=row['statistics']
   assert (closed,opened)==(st['closed_leaves'],st['open_leaves']) and row['complete']==(opened==0)
   leafmap=dict(leaves(row['tree']))
   for seed in old[ordinal]['closed_branch_diagnostics']:
    assert leafmap[tuple(seed['path'])]=={'certificate':{'products':[],'identity':seed['identity']}}
   assert st['reused']==len(old[ordinal]['closed_branch_diagnostics']) and st['new_closed']+st['reused']==closed
   seed_total+=st['reused'];current[ordinal]=(ref,row)
 assert set(current)==set(range(9)) and seed_total==14
 depth2_closed=sum(r['statistics']['closed_leaves'] for _,r in current.values())
 deepplan=json.loads((OUT/'deeper_cover_plan.json').read_text());seen=set()
 for worker in range(2):
  assert (OUT/f'deeper_covers_{worker}.log').read_text().splitlines()[-1].startswith('done')
  for ref,row in read_rows(OUT/f'deeper_covers_{worker}.jsonl'):
   ordinal=row['ordinal'];assert ordinal in deepplan['ordinals'] and ordinal not in seen;seen.add(ordinal)
   prev=current[ordinal][1];assert row['key']==prev['key'] and row['stage12_index']==prev['stage12_index']
   n=kept(prev['tree'],row['tree']);closed,opened=cover.verify_partial(*c.constraints('one',freeze('one',row['key']),original=True),6,row['tree']);st=row['statistics']
   assert n==st['old_closed_kept'] and n+st['new_closed']==closed and (closed,opened)==(st['closed_leaves'],st['open_leaves']) and row['complete']==(opened==0)
   current[ordinal]=(ref,row)
 assert seen==set(deepplan['ordinals'])
 finalclosed=finalopen=usingproducts=0
 for ordinal,(ref,row) in current.items():
  finalclosed+=row['statistics']['closed_leaves'];finalopen+=row['statistics']['open_leaves']
  usingproducts+=sum(bool(leaf['certificate']['products']) for _,leaf in leaves(row['tree']) if 'certificate' in leaf)
  if row['complete']:
   key=freeze('one',row['key']);cover.verify_complete(*c.constraints('one',key,original=True),6,row['tree']);add('one',key,ref,'covers')
 tracks['covers']={'classes':9,'reused_seed_leaves':seed_total,'depth2_closed_leaves':depth2_closed,'deeper_classes':len(seen),'final_closed_leaves':finalclosed,'new_closed_leaves':finalclosed-seed_total,'final_open_leaves':finalopen,'closed_leaves_using_products':usingproducts,'complete_covers':checked['covers'],'complete_finite_pass':True}
 print('Cover leaves verified',tracks['covers'],flush=True)
 seen={'one':set(),'two':set()};status=Counter();attemptcount=0
 for worker in range(plan['family_proof_workers']):
  assert (OUT/f'family_proofs_{worker}.log').read_text().splitlines()[-1].startswith('done')
  for ref,row in read_rows(OUT/f'family_proofs_{worker}.jsonl'):
   mode=row['mode'];index=row['index'];key=freeze(mode,row['key']);ordinal=row['ordinal']
   assert index not in seen[mode] and index==selections[mode][ordinal] and ordinal%plan['family_proof_workers']==worker and key==keys[mode][index];seen[mode].add(index)
   assert 1<=len(row['attempts'])<=2
   for attempt,(degree,seconds) in zip(row['attempts'],[(5,2.),(6,4.)]):
    assert attempt['degree']==degree and attempt['seconds']==seconds and 0<=attempt['products']<=192;status[(mode,degree,attempt['status'])]+=1;attemptcount+=1
   if 'certificate' in row:
    assert row['attempts'][-1]['status']==0;products.verify(*c.constraints(mode,key,original=True),c.nv(mode),row['certificate']);add(mode,key,ref,'family_products')
   else:assert len(row['attempts'])==2 and all(a['status']!=0 for a in row['attempts'])
 for mode in seen:assert seen[mode]==set(selections[mode])
 tracks['family_products']={'classes':{m:len(v) for m,v in seen.items()},'attempts':attemptcount,'status_counts':{str(k):v for k,v in status.items()},'certificates':checked['family_products'],'complete_finite_pass':True}
 longplan=json.loads((OUT/'long_family_plan.json').read_text());assert longplan['indices']==inventory['two']['greedy_rounds'][0]
 assert set.union(*(memberships['two'][i] for i in longplan['indices']))==set(range(352))
 seen=set();status=Counter();attemptcount=0
 for worker in range(longplan['workers']):
  assert (OUT/f'long_family_{worker}.log').read_text().splitlines()[-1].startswith('done')
  for ref,row in read_rows(OUT/f'long_family_{worker}.jsonl'):
   ordinal=row['ordinal'];index=row['index'];key=freeze('two',row['key']);assert ordinal not in seen and ordinal%longplan['workers']==worker and index==longplan['indices'][ordinal] and key==keys['two'][index];seen.add(ordinal)
   for a,method in zip(row['attempts'],longplan['methods']):assert a['method']==method and 0<=a['products']<=longplan['limit'];status[(method,a['status'])]+=1;attemptcount+=1
   if 'certificate' in row:
    assert row['attempts'][-1]['status']==0;products.verify(*c.constraints('two',key,original=True),7,row['certificate']);add('two',key,ref,'long_family_products')
   else:assert len(row['attempts'])==len(longplan['methods']) and all(a['status']!=0 for a in row['attempts'])
 assert seen==set(range(len(longplan['indices'])))
 tracks['long_family_products']={**longplan,'attempts':attemptcount,'status_counts':{str(k):v for k,v in status.items()},'certificates':checked['long_family_products'],'complete_finite_pass':True}
 # Exact rational interval verification is required for every proposed witness.
 attempts={};new={};numeric=Counter();proposed=set()
 for worker in range(plan['realization_workers']):
  assert (OUT/f'realizations_{worker}.log').read_text().splitlines()[-1].startswith('done')
  for ref,row in read_rows(OUT/f'family_attempts_{worker}.jsonl'):
   identifier=row['id'];assert identifier not in attempts;attempts[identifier]=row;numeric[row['status']]+=1
   if row['kind']=='word':
    index,trial=divmod(identifier,8);assert row['target_index']==index and row['trial']==trial and row['target']==family[index] and index%plan['realization_workers']==worker and row['maxiter']==250
   else:assert row['kind']=='critical' and row['trial']==identifier-2816 and row['trial']%plan['realization_workers']==worker and row['maxiter']==400
   proposed.update(row.get('certified_words',[]))
   if 'certified_word' in row:proposed.add(row['certified_word'])
  for ref,row in read_rows(OUT/f'family_witnesses_{worker}.jsonl'):
   w=row['word'];cert=row['certificate'];assert w in wordset and w not in known and w<w[::-1] and derivative_word(w) in (TAIL,TAIL[::-1]);verify_witness(w,cert,7);verify_witness(w[::-1],reflected(cert),7);new.setdefault(w,cert)
 assert set(attempts)==set(range(2944)) and set(new)<=proposed
 tracks['realizations']={'family_words':len(family),'word_starts':2816,'critical_starts':128,'total_attempts':len(attempts),'outcomes':dict(numeric),'new_words':2*len(new),'complete_finite_pass':True}
 ledger={};by_method=Counter();by_model=Counter()
 for w in words:
  matches=[(bad[mode][key],mode,key) for mode in keys for key in signatures(mode,w) if key in bad[mode]]
  if not matches:continue
  (_,method,ref),mode,key=min(matches)
  for v in (w,w[::-1]):assert key in (ap.signatures_independent(v,pairs=ap.PAIRS) if mode=='two' else signatures(mode,v))
  ledger[w]=(method,mode,key,ref);by_method[method]+=2;by_model[mode]+=2
 assert not set(new)&set(ledger)
 remaining=wordset-set(new)-set(ledger);lower=base['certified_realizations']+2*len(new);upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger);assert upper-lower==2*len(remaining)
 with gzip.open(OUT/'certificates_n7_new.jsonl.gz','wt') as f:
  for w,cert in sorted(new.items()):f.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:
  for w in sorted(remaining):f.write(w+'\n')
 with gzip.open(OUT/'exclusion_ledger.tsv.gz','wt') as f:
  f.write('canonical_word\tmethod\tmodel\tcertificate_file_and_zero_based_line\n')
  for w,(method,mode,key,ref) in sorted(ledger.items()):f.write('\t'.join((w,method,mode,ref))+'\n')
 family_status=[]
 for w in family:
  canonical=min(w,w[::-1]);status='realized' if canonical in new else 'excluded' if canonical in ledger else 'unresolved'
  family_status.append({'word':w,'status':status,'reference':ledger[canonical][3] if canonical in ledger else ''})
 (OUT/'target_family_status.json').write_text(json.dumps(family_status,indent=2)+'\n')
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(v) for w in set(known)|set(new) for v in (w,w[::-1]));tu=Counter(derivative_word(v) for w in remaining for v in (w,w[::-1]));te=Counter(derivative_word(v) for w in ledger for v in (w,w[::-1]));tn=Counter(derivative_word(v) for w in new for v in (w,w[::-1]))
 assert len(sextics)==2706 and (set(tk)|set(tu)|set(te)|set(tn))<=set(sextics)
 assert sum(tk.values())==lower and sum(tu.values())==upper-lower and sum(te.values())==2*len(ledger)
 families=[{'tail':tail,'certified_realizations':tk[tail],'new_realizations':tn[tail],'new_exclusions':te[tail],'unresolved':tu[tail],'status':'extends' if tk[tail] else 'unresolved' if tu[tail] else 'does_not_extend'} for tail in sextics]
 with (OUT/'derivative_families.tsv').open('w') as f:
  cols=list(families[0]);f.write('\t'.join(cols)+'\n')
  for row in families:f.write('\t'.join(str(row[k]) for k in cols)+'\n')
 priorities=sorted((r for r in families if r['unresolved']),key=lambda r:(bool(r['certified_realizations']),-r['unresolved'],r['tail']));(OUT/'residual_priorities.json').write_text(json.dumps(priorities,indent=2)+'\n')
 result={'degree':7,'previous_lower_bound':base['certified_realizations'],'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':2*len(new),'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(remaining),'certificates_checked_by_method':dict(checked),'new_exclusions_by_method':dict(by_method),'new_exclusions_by_model':dict(by_model),'inventories':inventory,'tracks':tracks,'target_family':{'tail':TAIL,'initial_words':352,'statuses':dict(Counter(r['status'] for r in family_status)),'fully_classified':not any(r['status']=='unresolved' for r in family_status)},'derivative_tail_classification':dict(Counter(r['status'] for r in families)),'complete_classification':False,'upper_bound_assumption':base['upper_bound_assumption'],'audit_wall_seconds':time.monotonic()-start}
 if ledger:
  w=min(ledger);method,mode,key,ref=ledger[w];row=read_reference(ref)
  (OUT/'example_exclusion.json').write_text(json.dumps({'word':w,'reflection':w[::-1],'method':method,'mode':mode,'key':key,'source_reference':ref,'tree':row.get('tree'),'certificate':row.get('certificate')},indent=2)+'\n')
 (OUT/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
