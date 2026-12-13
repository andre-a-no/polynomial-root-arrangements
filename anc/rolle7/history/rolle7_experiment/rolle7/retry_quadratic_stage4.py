import gzip,json,time
from .anchor_model import ROOT
from .quadratic_feas import Solver
from .quadratic import verify

def main():
    out=ROOT/'results/stage4';old=ROOT/'results/stage3'
    with gzip.open(old/'unresolved_canonical.txt.gz','rt') as f:unresolved={w.strip() for w in f}
    failures=set()
    for path in old.glob('full_quadratic_*_8.jsonl'):
        for line in path.open():
            row=json.loads(line)
            if row.get('type')=='numerical_failure' and row['word'] in unresolved:failures.add(row['word'])
    solver=Solver(seconds=30,warm=False);started=time.monotonic();certs=failed=0
    with (out/'quadratic_retry.jsonl').open('w') as stream:
        for i,w in enumerate(sorted(failures)):
            result,status=solver.solve(w);row={'word':w,'status':status,'type':'feasible_relaxation' if status==2 else 'numerical_failure'}
            if result:verify(w,result['certificate'],7);row.update(type='certificate',**result);certs+=1
            if status not in(0,2):failed+=1
            stream.write(json.dumps(row,separators=(',',':'))+'\n');stream.flush();print(i+1,len(failures),status,flush=True)
    (out/'quadratic_retry.stats.json').write_text(json.dumps({'total':len(failures),'certificates':certs,'numerical_failures':failed,'seconds':time.monotonic()-started},indent=2)+'\n')
if __name__=='__main__':main()
