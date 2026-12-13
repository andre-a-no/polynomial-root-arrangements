"""Exact replay of stage fourteen; numerical discovery is never rerun here."""
from pathlib import Path
from collections import Counter,defaultdict
import json,gzip,time
from .stage13_common import ROOT,freeze,geometry,signatures,known_records,read_reference,TAIL
from . import multinode_confluent as c,square_cone as sq,square_cover as cov
from . import extreme_multiplicities as ext,zero_jet_hermite as zero,all_marker_pairs as ap
from .words import derivative_word
from .witnesses import verify_witness
from .search import reflected
OUT=ROOT/'results/stage14';OLD=ROOT/'results/stage13'

def read_rows(path):
 for i,l in enumerate(path.read_text().splitlines()):yield str(path.relative_to(ROOT))+':'+str(i),json.loads(l)
def completed(prefix,workers):
 for i in range(workers):assert (OUT/f'{prefix}_{i}.log').read_text().splitlines()[-1].startswith('done')
def kept(old,new):
 if 'certificate' in old or 'square_certificate' in old:assert old==new;return 1
 if 'open' in old:return 0
 assert all(old[k]==new[k] for k in ('i','j','ratio'))
 return sum(kept(old[b],new[b]) for b in ('equal','above','below'))
def leaves(t,path=()):
 if 'i' not in t:yield path,t
 else:
  for b in ('equal','above','below'):yield from leaves(t[b],path+(b,))
def balanced(keys,counts,initial,limit):
 selected=list(initial);used=set(initial);groups=defaultdict(list)
 for i,k in enumerate(keys):
  if counts[k]>0 and i not in used:groups[geometry('one' if len(k)==7 else 'two',k)].append(i)
 for g in groups.values():g.sort(key=lambda i:(-counts[keys[i]],i))
 offset=0
 while len(selected)<limit:
  for g in sorted(groups):
   if offset<len(groups[g]):selected.append(groups[g][offset])
   if len(selected)==limit:break
  offset+=1
 return selected

def main():
 started=time.monotonic();base=json.loads((OLD/'summary.json').read_text());known=known_records()
 with gzip.open(OLD/'unresolved_canonical.txt.gz','rt') as f:words=[l.strip() for l in f]
 assert len(words)==len(set(words))==162408 and len(known)==52323
 family=json.loads((OLD/'family_words.json').read_text());assert len(family)==352 and all(min(w,w[::-1]) in set(words) for w in family)
 keys={};counts={};selected_family={}
 with gzip.open(OLD/'exclusion_ledger.tsv.gz','rt') as f:next(f);old_excluded=[l.split('\t')[0] for l in f]
 for mode in ('one','two'):
  keys[mode]=[freeze(mode,k) for k in json.loads((OLD/(mode+'_keys.json')).read_text())];counts[mode]=dict(zip(keys[mode],json.loads((OLD/(mode+'_coverages.json')).read_text())))
  for w in old_excluded:
   for k in signatures(mode,w):
    if k in counts[mode]:counts[mode][k]-=1
  assert all(n>=0 for n in counts[mode].values());selected_family[mode]=json.loads((OLD/(mode+'_family_selected.json')).read_text())
 plan=json.loads((OUT/'balanced_pairs_plan.json').read_text());groups=defaultdict(list);skip=set(selected_family['two'])
 for i,k in enumerate(keys['two']):
  if counts['two'][k]>0 and i not in skip:groups[geometry('two',k)].append(i)
 for g in groups.values():g.sort(key=lambda i:(-counts['two'][keys['two'][i]],i))
 expected=[];offset=0
 while len(expected)<128:
  for g in sorted(groups):
   if offset<len(groups[g]):expected.append(groups[g][offset])
   if len(expected)==128:break
  offset+=1
 assert expected==[r['stage13_index'] for r in plan['rows']]
 eplan=json.loads((OUT/'extreme_plan.json').read_text());expected_ext=[]
 for mode,limit in [('one',1024),('two',512)]:
  initial=[i for i in selected_family[mode] if counts[mode][keys[mode][i]]>0]
  expected_ext.extend((mode,i) for i in balanced(keys[mode],counts[mode],initial,limit))
 assert expected_ext==[(r['mode'],r['stage13_index']) for r in eplan['rows']]
 zplan=json.loads((OUT/'zerojet_plan.json').read_text());expected_zero=list(expected_ext);used=set(expected_zero)
 for r in json.loads((OLD/'two_family_keys.json').read_text()):
  item=('two',r['index'])
  if item not in used:expected_zero.append(item);used.add(item)
 assert expected_zero==[(r['mode'],r['stage13_index']) for r in zplan['rows']]
 assert len(expected_zero)==2354
 for rows in (plan['rows'],eplan['rows'],zplan['rows']):
  for r in rows:
   mode=r.get('mode','two');k=freeze(mode,r['key']);assert k==keys[mode][r['stage13_index']] and counts[mode][k]>0
   if 'residual_coverage' in r:assert r['residual_coverage']==counts[mode][k]
 print('Frozen selections verified',len(expected),len(expected_ext),len(expected_zero),flush=True)
 bad={'one':{},'two':{}};checked=Counter();tracks={};methods=['square_family','square_balanced','covers','extreme_jets','zero_jets']
 def add(mode,key,ref,method):
  checked[method]+=1;candidate=(methods.index(method),method,ref)
  if key not in bad[mode] or candidate<bad[mode][key]:bad[mode][key]=candidate
 def history_counts(history):
  if not history:return 0,0,0
  assert [h['iteration'] for h in history]==list(range(len(history)))
  return len(history),sum(h.get('new_cuts',0) for h in history),max(h['squares'] for h in history)
 target_indices=json.loads((OLD/'long_family_plan.json').read_text())['indices']
 for prefix,limit in [('pairs_d4',8),('pairs_d4_deep',40)]:
  completed(prefix,3);seen=set();rounds=cuts=max_used=exactmoments=0
  for worker in range(3):
   for ref,row in read_rows(OUT/f'{prefix}_{worker}.jsonl'):
    ordinal=row['ordinal'];index=row['stage13_index'];key=freeze('two',row['key']);assert ordinal not in seen and ordinal%3==worker and index==target_indices[ordinal] and key==keys['two'][index];seen.add(ordinal)
    assert row['degree']==4 and row['max_rounds']==limit and row['lp_seconds']==8 and len(row['history'])<=limit
    n,k,mx=history_counts(row['history']);rounds+=n;cuts+=k;max_used=max(max_used,mx)
    if row.get('moment'):
     from . import primal_cache,polynomial_cone as pc
     E,B=c.constraints('two',key,original=True);A,labels,_=pc.build(E,B,7,row['moment']['degree']);assert primal_cache.feasible(A,labels,row['moment']['values']);exactmoments+=1
    if 'certificate' in row:sq.verify(*c.constraints('two',key,original=True),7,row['certificate']);add('two',key,ref,'square_family')
  assert seen==set(range(12));tracks[prefix]={'classes':12,'max_rounds':limit,'lp_rounds':rounds,'proposed_square_cuts':cuts,'maximum_squares_in_solved_lp':max_used,'exact_original_relaxation_moments':exactmoments,'complete_finite_pass':True}
  print('Square family pass verified',prefix,flush=True)
 completed('balanced',plan['workers']);seen=set();rounds=cuts=0
 for worker in range(plan['workers']):
  for ref,row in read_rows(OUT/f'balanced_{worker}.jsonl'):
   i=row['ordinal'];assert i not in seen and i%plan['workers']==worker;seen.add(i);source=plan['rows'][i]
   assert all(row[k]==v for k,v in source.items());key=freeze('two',row['key']);assert len(row['history'])<=plan['max_rounds'];n,k,_=history_counts(row['history']);rounds+=n;cuts+=k
   if 'certificate' in row:sq.verify(*c.constraints('two',key,original=True),7,row['certificate']);add('two',key,ref,'square_balanced')
 assert seen==set(range(128));tracks['balanced_squares']={'classes':128,'lp_rounds':rounds,'proposed_square_cuts':cuts,'complete_finite_pass':True}
 # Every closed leaf remains an exact contradiction; all open faces are kept.
 completed('covers',3);current={};cover_rounds=cover_cuts=new_splits=0
 for worker in range(3):
  for ref,row in read_rows(OUT/f'covers_{worker}.jsonl'):
   ordinal=row['ordinal'];assert ordinal not in current and ordinal%3==worker;source=read_reference(row['source_reference']);assert row['key']==source['key'] and ordinal==source['ordinal']
   key=freeze('one',row['key']);closed,opened=cov.verify(*c.constraints('one',key,original=True),6,row['tree']);st=row['statistics']
   assert kept(source['tree'],row['tree'])==st['old_closed_kept'] and st['old_closed_kept']+st['new_closed']==closed
   assert (closed,opened)==(st['closed_leaves'],st['open_leaves']) and row['complete']==(opened==0)
   assert len(row['attempts'])==st['systems_attempted'] and sum(len(a['history']) for a in row['attempts'])==st['lp_rounds']
   for a in row['attempts']:history_counts(a['history'])
   cover_rounds+=st['lp_rounds'];cover_cuts+=st['square_cuts'];new_splits+=st['new_splits'];current[ordinal]=(ref,row)
 assert set(current)==set(range(9))
 extra=json.loads((OUT/'last_branch.json').read_text());old=current[5][1];assert extra['ordinal']==5 and extra['key']==old['key'] and extra['source_reference']==current[5][0];assert kept(old['tree'],extra['tree'])==8
 closed,opened=cov.verify(*c.constraints('one',freeze('one',extra['key']),original=True),6,extra['tree']);assert (closed,opened)==(extra['closed_leaves'],extra['open_leaves']) and extra['complete']==(opened==0)
 assert len(extra['attempts'])==1 and extra['attempts'][0]['degree']==6;current[5]=('results/stage14/last_branch.json',extra)
 closed_total=open_total=square_leaves=using_squares=0
 for ordinal,(ref,row) in current.items():
  for path,leaf in leaves(row['tree']):
   if 'open' in leaf:open_total+=1
   else:
    closed_total+=1
    if 'square_certificate' in leaf:square_leaves+=1;using_squares+=bool(leaf['square_certificate']['squares'])
  if row['complete']:
   key=freeze('one',row['key']);cov.verify(*c.constraints('one',key,original=True),6,row['tree'],complete=True);add('one',key,ref,'covers')
 tracks['covers']={'classes':9,'old_closed_leaves':35,'closed_leaves':closed_total,'new_closed_leaves':closed_total-35,'open_leaves':open_total,'new_splits':new_splits,'new_verified_identity_leaves':square_leaves,'leaves_using_nonnegative_squares':using_squares,'lp_rounds_before_degree6':cover_rounds,'proposed_cuts_before_degree6':cover_cuts,'degree6_rounds':len(extra['attempts'][0]['history']),'complete_covers':checked['covers'],'complete_finite_pass':True}
 print('All partial cover identities verified',tracks['covers'],flush=True)
 for prefix,source_plan,module,method in [('extremes',eplan,ext,'extreme_jets'),('zerojets',zplan,zero,'zero_jets')]:
  completed(prefix,source_plan['workers']);seen=set();statuses=Counter();added_conditions=Counter();using_new=0
  for worker in range(source_plan['workers']):
   expected_rows=source_plan['rows'][worker::source_plan['workers']];actual=list(read_rows(OUT/f'{prefix}_{worker}.jsonl'));assert len(actual)==len(expected_rows)
   for (ref,row),source in zip(actual,expected_rows):
    # The composite key is authoritative; early extreme-run display ordinals
    # were nonsequential, and never selected jobs or bound any certificate.
    assert all(row[k]==v for k,v in source.items());identity=(row['mode'],row['stage13_index']);assert identity not in seen;seen.add(identity);mode=row['mode'];key=freeze(mode,row['key']);statuses[row['status']]+=1
    if 'certificate' in row:
     assert row['status']==0;module.verify(mode,key,row['certificate']);add(mode,key,ref,method)
     Eold,Bold=c.constraints(mode,key,original=True)
     using_new+=any(k=='E' and i>=len(Eold) or k=='B' and i>len(Bold) for k,i,m,w in row['certificate']['terms'])
    else:assert row['status']!=0
  assert seen=={(r['mode'],r['stage13_index']) for r in source_plan['rows']}
  tracks[prefix]={'systems':len(seen),'systems_by_mode':dict(Counter(m for m,i in seen)),'status_counts':dict(statuses),'accepted_certificates':checked[method],'accepted_using_new_conditions':using_new,'degree':4,'lp_seconds':.8,'complete_finite_pass':True}
  print('Hermite pass verified',prefix,len(seen),checked[method],flush=True)
 # Saved feasible moments are NOT realizations. Verify their exact defect.
 from verify_stage14_moments import diagnose
 diagnostics=json.loads((OUT/'moment_diagnostics.json').read_text());seen=set()
 for record in diagnostics['records']:
  source=read_reference(record['source_reference']);index=source['stage13_index'];assert index not in seen;seen.add(index)
  key=freeze('two',source['key']);moment=source['moment'];obstruction=diagnose(*c.constraints('two',key,original=True),7,moment['degree'],moment['values']);assert obstruction==record['square_obstruction'] and record['exact_feasible']
 assert len(seen)==diagnostics['exact_feasible_systems'];assert sum(r['square_obstruction'] is not None for r in diagnostics['records'])==diagnostics['negative_square_obstructions']
 # Different realization parameterization, still accepted only by intervals.
 rplan=json.loads((OUT/'direct_root_plan.json').read_text());completed('roots',rplan['workers']);controls={r['word']:r['roots'] for r in rplan['controls']};assert len(controls)==19
 from .quadratic import ordering
 def positions(word):order=ordering(word);return [order.index(i) for i in range(28)]
 cp={w:positions(w) for w in controls}
 for w,roots in controls.items():assert known[w]['roots']==roots
 assert [r['word'] for r in rplan['targets']]==family
 for row in rplan['targets']:
  target=positions(row['word']);assert row['controls']==sorted(controls,key=lambda w:(sum(abs(a-b) for a,b in zip(target,cp[w])),w))[:4]
 seen=set();statuses=Counter();new={};proposals=set()
 for worker in range(rplan['workers']):
  for ref,row in read_rows(OUT/f'root_attempts_{worker}.jsonl'):
   identifier=row['id'];i,trial=divmod(identifier,6);assert identifier not in seen and i%rplan['workers']==worker and row['target_index']==i and row['trial']==trial and row['target']==family[i];seen.add(identifier);statuses[row['status']]+=1
   assert row['source']==rplan['targets'][i]['controls'][trial if trial<4 else 0]
   if 'certified_word' in row:proposals.add(row['certified_word'])
  for ref,row in read_rows(OUT/f'root_witnesses_{worker}.jsonl'):
   w=row['word'];cert=row['certificate'];assert w in set(words) and w<w[::-1] and w not in known;verify_witness(w,cert,7);verify_witness(w[::-1],reflected(cert),7);new.setdefault(w,cert)
 assert seen==set(range(2112)) and set(new)<=proposals
 tracks['direct_roots']={'targets':352,'starts':2112,'status_counts':dict(statuses),'new_realized_words':2*len(new),'complete_finite_pass':True}
 ledger={};contributions=Counter()
 for w in words:
  matches=[(bad[mode][k],mode,k) for mode in bad for k in signatures(mode,w) if k in bad[mode]]
  if not matches:continue
  (_,method,ref),mode,key=min(matches)
  for v in (w,w[::-1]):assert key in (ap.signatures_independent(v,pairs=ap.PAIRS) if mode=='two' else signatures(mode,v))
  ledger[w]=(method,mode,key,ref);contributions[method]+=2
 assert not set(new)&set(ledger)
 remaining=set(words)-set(new)-set(ledger);lower=base['certified_realizations']+2*len(new);upper=base['upper_bound_conditional_on_degree6_completeness']-2*len(ledger);assert upper-lower==2*len(remaining)
 with gzip.open(OUT/'certificates_n7_new.jsonl.gz','wt') as f:
  for w,cert in sorted(new.items()):f.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
 with gzip.open(OUT/'unresolved_canonical.txt.gz','wt') as f:
  for w in sorted(remaining):f.write(w+'\n')
 with gzip.open(OUT/'exclusion_ledger.tsv.gz','wt') as f:
  f.write('canonical_word\tmethod\tmodel\tcertificate_file_and_zero_based_line\n')
  for w,(method,mode,key,ref) in sorted(ledger.items()):f.write('\t'.join((w,method,mode,ref))+'\n')
 sextics=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()));tk=Counter(derivative_word(v) for w in set(known)|set(new) for v in (w,w[::-1]));tu=Counter(derivative_word(v) for w in remaining for v in (w,w[::-1]));te=Counter(derivative_word(v) for w in ledger for v in (w,w[::-1]));tn=Counter(derivative_word(v) for w in new for v in (w,w[::-1]))
 assert len(sextics)==2706 and sum(tk.values())==lower and sum(tu.values())==upper-lower
 families=[{'tail':tail,'certified_realizations':tk[tail],'new_realizations':tn[tail],'new_exclusions':te[tail],'unresolved':tu[tail],'status':'extends' if tk[tail] else 'unresolved' if tu[tail] else 'does_not_extend'} for tail in sextics]
 with (OUT/'derivative_families.tsv').open('w') as f:
  columns=list(families[0]);f.write('\t'.join(columns)+'\n')
  for row in families:f.write('\t'.join(str(row[k]) for k in columns)+'\n')
 target_status=[{'word':w,'status':'realized' if min(w,w[::-1]) in new else 'excluded' if min(w,w[::-1]) in ledger else 'unresolved'} for w in family]
 (OUT/'target_family_status.json').write_text(json.dumps(target_status,indent=2)+'\n')
 summary={'degree':7,'previous_lower_bound':base['certified_realizations'],'previous_upper_bound':base['upper_bound_conditional_on_degree6_completeness'],'certified_realizations':lower,'new_realizations':2*len(new),'newly_excluded_words':2*len(ledger),'upper_bound_conditional_on_degree6_completeness':upper,'unresolved_words':2*len(remaining),'certificates_checked_by_method':dict(checked),'new_exclusions_by_method':dict(contributions),'tracks':tracks,'moment_diagnostics':{k:v for k,v in diagnostics.items() if k!='records'},'target_family':{'tail':TAIL,'words':352,'statuses':dict(Counter(r['status'] for r in target_status)),'fully_classified':not any(r['status']=='unresolved' for r in target_status)},'derivative_tail_classification':dict(Counter(r['status'] for r in families)),'complete_classification':False,'upper_bound_assumption':base['upper_bound_assumption'],'audit_wall_seconds':time.monotonic()-started}
 (OUT/'summary_before_tail.json').write_text(json.dumps(summary,indent=2)+'\n')
 (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)
 if (OUT/'tail_square_plan.json').exists():
  from .audit_stage14_tails import main as tail_audit
  tail_audit()
if __name__=='__main__':main()
