"""Freeze every unresolved, not-yet-realized derivative/mean-sign class."""
from pathlib import Path
from collections import Counter
import csv,gzip,json,shutil
from rolle7.stage13_common import known_records
from rolle7.primitive import signature
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/stage16'
def key(word):
 tail,sign=signature(word);return min((tail,sign),(tail[::-1],-sign))
def main():
 OUT.mkdir(exist_ok=True)
 families={r['tail']:r for r in csv.DictReader((ROOT/'results/stage15/derivative_families.tsv').open(),delimiter='\t')}
 with gzip.open(ROOT/'results/stage15/unresolved_canonical.txt.gz','rt') as f:counts=Counter(key(w.strip()) for w in f)
 known=known_records();controls={}
 for w in sorted(known):controls.setdefault(key(w),w)
 candidates={k:n for k,n in counts.items() if k not in controls}
 rows=[{'index':i,'tail':k[0],'mean_sign':k[1],'canonical_pairs':n,'oriented_words':2*n,'tail_status':families[k[0]]['status']}
  for i,(k,n) in enumerate(sorted(candidates.items(),key=lambda kv:(-kv[1],kv[0])))]
 assert len(rows)==251 and sum(r['oriented_words'] for r in rows)==43408
 assert rows[0]['tail']=='012031042315204103210' and rows[0]['mean_sign']==-1 and rows[0]['canonical_pairs']==352
 plan={'grid':2**20,'epsilon':0,'maxdepth':64,'workers':8,'initial_budget':8191,'refined_budget':65535,'rows':rows,
  'all_residual_signature_classes':len(counts),'known_realized_signature_classes':len(set(counts)&set(controls)),
  'known_realized_signature_unresolved_words':2*sum(n for k,n in counts.items() if k in controls),
  'candidate_signature_classes':len(rows),'candidate_oriented_words':2*sum(candidates.values()),
  'unresolved_tail_count':sum(r['status']=='unresolved' for r in families.values()),
  'selection':'all residual reflection-canonical (derivative tail, mean sign) classes without an exact realization'}
 plan['refinement_rule']={'mandatory_indices':[0],'max_additional_candidates':47,'ranking':'ascending initial open leaves / canonical-pair coverage; exact rational comparison; index tie break','eligible':'initial cover incomplete and no exact new witness','budget_total_nodes':65535,'preserve_closed_leaves':True}
 plan['center_probe']={'candidate_box_limit':128,'feasible_center_limit':2,'phases':['initial','refined'],'acceptance':'integer sign-change witness only'}
 (OUT/'plan.json').write_text(json.dumps(plan,indent=2)+'\n')
 (OUT/'known_signature_controls.json').write_text(json.dumps([{'tail':k[0],'mean_sign':k[1],'word':controls[k],'unresolved_oriented_words':2*n} for k,n in sorted(counts.items()) if k in controls],separators=(',',':'))+'\n')
 if not (OUT/'BASELINE_STAGE15_SHA256SUMS').exists():shutil.copy2(ROOT/'SHA256SUMS',OUT/'BASELINE_STAGE15_SHA256SUMS')
 for name in ('Rolle_words_degree7_progress_2026-11-17.md','README.md','NEXT_STEPS.md'):
  target=ROOT/'results/stage15'/name
  if not target.exists():shutil.copy2(ROOT/name,target)
 print({k:v for k,v in plan.items() if k!='rows'})
if __name__=='__main__':main()
