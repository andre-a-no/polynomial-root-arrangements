from base53 import *
from search53 import cross_one,WORK
from regional52 import matrices,inherit
from harmonic52 import new_rows
from spectral53 import data
from shape_bounds50 import vectors
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
import numpy as np,lp49
def job(args):
    w,buffer,sb,stage=args
    _,ratio,ss=json.loads(gzip.decompress(buffer));A,E=matrices(w)
    A=np.unique(np.vstack((A,new_rows(w,ratio))),axis=0);lp49.matrices=lambda word:(A,E)
    _,proof=lp49.solve(w)
    qb=[min(d)*65536 for d in lp49.directions()]
    for i,b,*_ in proof:qb[i]=b
    for i,b,*_ in ss:sb[i]=max(b,sb[i])
    with TemporaryDirectory(dir=WORK/'project')as tmp:
        for rev in [False,True]:
            if cross_one(w,rev,sb,qb,Path(tmp),WORK/'cross_bin',60,2500):
                return w,[w,rev,proof]
    return w,None
def run():
    from scan52 import load_bounds
    inherit();ds=data();reg=load_bounds(True);out=WORK/'project';out.mkdir(exist_ok=True)
    ws=ordered()[:int(sys.argv[1])]
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,(w,r) in enumerate(pool.map(job,((w,ds[w],reg[w],'project') for w in ws),chunksize=2)):
            if r:(out/(w+'.json')).write_text(json.dumps(r,separators=(',',':')))
            if i%100==99:print(i+1,flush=True)
    (out/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
