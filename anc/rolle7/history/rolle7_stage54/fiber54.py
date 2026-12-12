"""Full Q chart with level bisection and unconditional derivative spacing rows."""
from base54 import *
from build53 import emit
from search53 import both_shapes,qbounds,cross_one
from harmonic52 import new_rows
from regional52 import matrices,inherit
from spectral53 import data
from allmarkers53 import save_rows
from cover49 import domains
from spacing54 import catalog
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
import numpy as np
def job(args):
    w,buf,sb,qb,rev=args;A,E=matrices(w);_,raw,_=json.loads(gzip.decompress(buf))
    spacing,_=catalog(w);A=np.unique(np.vstack((A,new_rows(w,raw),spacing)),axis=0)
    t,m,*_=domains(w,*inherit(),False,rev);flip=(t,m)!=signature(w)
    dst=W/'fiber'
    with TemporaryDirectory(dir=dst)as d:
        sub=Path(d);save_rows(w,flip,A,E,sub/(w+'.lin.x'))
        ok=cross_one(w,rev,sb,qb,sub,W/'fiber_bin',62,2100)
    if ok:(dst/(w+'.yes')).write_text(str(int(rev)))
def run():
    old={w for w in lines(S53/'runs/fiber.targets.gz')};ws=ordered('fiber54')[:int(sys.argv[1])];d=W/'fiber';d.mkdir(exist_ok=True)
    oldrev=False
    # The stage-53 fiber search used the same orientation throughout; reconstruct it from its positive replay records.
    recs=[json.loads(line) for line in lines(S53/'runs/replays.jsonl.gz')];dirs={r['reverse'] for r in recs if r['mode']=='fiber'}
    assert len(dirs)==1;oldrev=dirs.pop()
    emit(W,False,False,True);inherit();ds=data();sb=both_shapes();qb=qbounds()
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,_ in enumerate(pool.map(job,((w,ds[w],sb[w],qb[w],not oldrev if w in old else int(w[-7:],7)%2==0) for w in ws),chunksize=2)):
            if (i+1)%200==0:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
