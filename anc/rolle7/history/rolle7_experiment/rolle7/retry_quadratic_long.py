import json,time
from .anchor_model import ROOT
from .quadratic_feas import Solver
from .quadratic import verify

def main():
    out=ROOT/'results/stage4';failed=[json.loads(line)['word'] for line in (out/'quadratic_retry.jsonl').read_text().splitlines() if json.loads(line)['type']=='numerical_failure']
    solver=Solver(seconds=60,warm=False);solver.h.setOptionValue('presolve','on');solver.h.setOptionValue('simplex_iteration_limit',200000)
    started=time.monotonic();certs=failures=0
    with (out/'quadratic_retry_long.jsonl').open('w') as f:
        for i,w in enumerate(failed):
            result,status=solver.solve(w);r={'word':w,'status':status,'type':'feasible_relaxation' if status==2 else 'numerical_failure'}
            if result:verify(w,result['certificate'],7);r.update(type='certificate',**result);certs+=1
            if status not in(0,2):failures+=1
            f.write(json.dumps(r,separators=(',',':'))+'\n');f.flush();print(i+1,len(failed),status,flush=True)
    (out/'quadratic_retry_long.stats.json').write_text(json.dumps({'total':len(failed),'certificates':certs,'numerical_failures':failures,'seconds':time.monotonic()-started},indent=2)+'\n')
if __name__=='__main__':main()
