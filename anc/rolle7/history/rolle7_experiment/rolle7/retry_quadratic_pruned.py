import json,time
from .anchor_model import ROOT
from .quadratic import Solver,verify

def main():
    out=ROOT/'results/stage4';failed=[json.loads(x)['word'] for x in (out/'quadratic_retry_long.jsonl').read_text().splitlines() if json.loads(x)['type']=='numerical_failure'];solver=Solver();attempts=certs=0;started=time.monotonic()
    with (out/'quadratic_retry_pruned.jsonl').open('w') as f:
        for w in failed:
            result=None
            for removed in range(27):
                result,status=solver.solve(w,set(range(27))-{removed});attempts+=1
                print(removed,status,flush=True)
                if result:verify(w,result['certificate'],7);break
            row={'word':w,'type':'numerical_failure','status':status}
            if result:row.update(type='certificate',**result);certs+=1
            f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush()
    (out/'quadratic_retry_pruned.stats.json').write_text(json.dumps({'total':len(failed),'attempts':attempts,'certificates':certs,'numerical_failures':len(failed)-certs,'seconds':time.monotonic()-started},indent=2)+'\n')
if __name__=='__main__':main()
