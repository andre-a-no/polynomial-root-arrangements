from base53 import *
from search53 import cross_one,WORK,qbounds
from scan52 import load_bounds
from regional52 import matrices,inherit
from harmonic52 import new_rows
from spectral53 import data
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
from cover49 import domains
import numpy as np
def save_rows(w,flip,A,E,file):
    M=np.vstack((A,E,-E))
    if flip:M=M[:,::-1]
    cs=np.column_stack((-M[:,0],M[:,:-1]-M[:,1:],M[:,-1]))
    assert np.abs(cs).sum(axis=1).max()*100000<2**62
    rows=[]
    for r in cs:
        ids=np.flatnonzero(r);rows.append([len(ids),*[int(t) for i in ids for t in (i,r[i])]])
    file.write_text((w[::-1] if flip else w)+' '+str(len(rows))+'\n'+''.join(' '.join(map(str,r))+'\n' for r in rows))
def job(args):
    w,buf,sb,qb,rev,mode=args;_,ratio,sp=json.loads(gzip.decompress(buf));A,E=matrices(w)
    A=np.unique(np.vstack((A,new_rows(w,ratio))),axis=0)
    for i,b,*_ in sp:sb[i]=max(b,sb[i])
    t,m,*_=domains(w,*inherit(),False,rev);flip=(t,m)!=signature(w)
    with TemporaryDirectory(dir=WORK/mode)as d:
        sub=Path(d);save_rows(w,flip,A,E,sub/(w+'.lin.x'))
        ok=cross_one(w,rev,sb,qb,sub,WORK/('fiber_bin' if mode=='fiber' else 'secular' if mode=='sec' else 'full'),58,1200)
    return w,rev,ok
def run():
    from time import time
    inherit();ds=data();reg=load_bounds(True);q=qbounds()
    mode='fiber' if 'fiber' in sys.argv else 'sec' if 'sec' in sys.argv else 'allmarkers';out=WORK/mode;out.mkdir(exist_ok=True)
    ws=ordered();ws=([w for w in ws if open_first(w)]+[w for w in ws[1450:] if not open_first(w)]) if mode=='sec' else ws;ws=([w for w in ws if open_first(w)]+list(reversed([w for w in ws if not open_first(w)]))) if mode=='fiber' else ws;ws=ws[:int(sys.argv[1])];rev0=bool(int(sys.argv[3])) if len(sys.argv)>3 else False
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,(w,rev,ok) in enumerate(pool.map(job,((w,ds[w],reg[w],q[w],rev0,mode) for w in ws),chunksize=1)):
            if ok:(out/(w+'.yes')).write_text(str(int(rev)))
            if i%50==49:print(i+1,flush=True)
    (out/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
