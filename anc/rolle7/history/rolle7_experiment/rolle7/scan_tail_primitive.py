"""Test all still-unclassified sextic derivative tails for a real primitive.

Only critical-value signs are fixed during numerical search; the complete
word is then obtained from a constant-term fibre and verified exactly.
"""
import argparse,csv,json,time,warnings
from pathlib import Path
import numpy as np
from .full_height import optimize,fibre_candidates,certify_shape
from .words import derivative_word
from .scaled_primitive import numerical_roots
ROOT=Path(__file__).resolve().parents[1]
def main():
 warnings.filterwarnings('ignore',message='Values in x were outside bounds')
 ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=2);a=ap.parse_args();out=ROOT/'results/stage6'
 with (ROOT/'results/stage5/derivative_tail_counts.tsv').open() as f:
  tails=sorted({min(r['sextic_word'],r['sextic_word'][::-1]) for r in csv.DictReader(f,delimiter='\t') if r['status']=='unresolved'})
 targets={derivative_word(r['word']):r['word'] for r in json.loads((out/'height_targets.json').read_text())}
 path=out/f'tail_primitive_{a.start}_{a.workers}.jsonl';selected=tails[a.start::a.workers]
 with path.open('w') as f:
  for index,tail in enumerate(selected):
   started=time.monotonic();word=targets[tail];seed=2*numerical_roots(tail)-1;rng=np.random.default_rng(170000+tails.index(tail));attempts=[];witnesses=[]
   for trial in range(12):
    if trial==0:r=seed
    else:
     gaps=np.maximum(np.diff(seed),1e-10)*np.exp(rng.normal(0,(.05,.2,.6)[(trial-1)%3],5));r=-1+2*np.r_[0,np.cumsum(gaps)]/sum(gaps)
    try:
     proposed,stats=optimize(word,r,maxiter=180,critical_only=True);attempts.append(stats)
     if stats['scaled_margin']>1e-9:
      for w in fibre_candidates(proposed):
       cert=certify_shape(w,proposed)
       if cert:witnesses.append(cert)
      if witnesses:break
    except (ValueError,FloatingPointError,OverflowError,np.linalg.LinAlgError) as e:attempts.append({'numerical_error':str(e)})
   row={'tail':tail,'type':'witnesses' if witnesses else 'unresolved','attempts':attempts,'witnesses':witnesses,'seconds':time.monotonic()-started}
   f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush();print({'done':index+1,'total':len(selected),'witnesses':len(witnesses)},flush=True)
 rows=[json.loads(line) for line in path.read_text().splitlines()];stats={'done':len(rows),'total':len(selected),'all_tail_pairs':len(tails),'tails_with_witnesses':sum(bool(r['witnesses']) for r in rows),'witness_records':sum(len(r['witnesses']) for r in rows)}
 path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)
if __name__=='__main__':main()
