"""Use normalized coefficient and root enclosures to start all-pair interval subdivision."""
from base57 import *
from marked57 import initial,iteration,upd,model57,var,dual
from root57 import Q as GRID,UNIT,NV
from implicit57 import Q,render,verifier
from itertools import combinations
from scipy.optimize._highspy import _core as core
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
import numpy as np,subprocess
def prepare(w,k):
    lo,hi=initial(w);hist=[]
    for j in range(k):
        use=bool(j);status,p=iteration(w,lo,hi,use)
        if status=='PROOF':return hist,['F',use,p],None,None
        if status=='STOP':break
        if not p:break
        hist.append([use,p]);upd(lo,hi,p)
        if any(a>b for a,b in zip(lo,hi)):return hist,['E'],None,None
    return hist,None,lo,hi
def cred(w,lo,hi):
    data=model57(w,lo,hi,True);opt=data.solver();opt.run()
    if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:return None
    if opt.getObjectiveValue()>1e-10:
        p=dual(opt)
        if data.exact([0]*(NV+1),p)>0:return ['F',True,p]
        return None
    opt.changeColBounds(NV,0.,0.);ids=np.arange(NV+1,dtype=np.int32);cuts=[]
    for a,b in combinations(range(28),2):
        for sg in (-1,1):
            c=[0]*(NV+1);c[a]=-sg;c[b]=sg;opt.changeColsCost(NV+1,ids,np.array(c,dtype=float));opt.run()
            if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            base=(lo[b]-hi[a]) if sg==1 else (lo[a]-hi[b])
            if opt.getObjectiveValue()<base/GRID+12/Q:continue
            p=dual(opt);v=data.exact(c,p)*Q//(12*UNIT)
            if v>base*Q//(12*GRID):cuts.append([a,b,sg,v,p])
    return ['D',cuts]
def initialbox(lo,hi):
    B=np.zeros((28,28),np.int64);B[np.triu_indices(28,1)]=Q
    for a,b in combinations(range(28),2):
        B[b,a]=min(0,-((lo[b]-hi[a])*Q//(12*GRID)))
        B[a,b]=min(Q,-((lo[a]-hi[b])*Q//(12*GRID)))
    return B
def apply_bounds(B,cuts):
    for a,b,sg,v,p in cuts:
        if sg>0:B[b,a]=min(B[b,a],-v)
        else:B[a,b]=min(B[a,b],-v)
def seek(w,k,cap,d):
    hist,end,lo,hi=prepare(w,k)
    if end:return [hist,end]
    tag=cred(w,lo,hi)
    if tag is None:return
    if tag[0]=='F':return [hist,tag]
    cuts=tag[1];B=initialbox(lo,hi);apply_bounds(B,cuts)
    with TemporaryDirectory(dir=d)as sub:
        t=Path(sub);i=t/'in';o=t/'tree';i.write_text(render(w,B))
        subprocess.run([WORK/'distance',i,str(cap),o],check=True)
        if o.exists():return [hist,['D',cuts,o.read_text()]]
def verify(w,p):
    hist,end=p;lo,hi=initial(w);n=0
    for use,steps in hist:
        data=model57(w,lo,hi,use)
        for i,sg,v,ds in steps:
            assert 0<=i<28 and sg in (-1,1);c=var(i);c[i]=sg;assert v<=data.exact(c,ds)*GRID//UNIT;n+=1
        upd(lo,hi,steps)
    if end[0]=='E':
        assert any(a>b for a,b in zip(lo,hi));return n+1
    if end[0]=='F':
        _,use,ds=end;assert model57(w,lo,hi,use).exact([0]*(NV+1),ds)>0;return n+1
    tag,cuts,raw=end;assert tag=='D';data=model57(w,lo,hi,True);B=initialbox(lo,hi)
    for a,b,sg,v,ds in cuts:
        assert 0<=a<b<28 and sg in (-1,1);c=[0]*(NV+1);c[a]=-sg;c[b]=sg
        assert v<=data.exact(c,ds)*Q//(12*UNIT)
    apply_bounds(B,cuts);folder,exe=verifier()
    with TemporaryDirectory()as sub:
        t=Path(sub);i=t/'in';o=t/'tree';i.write_text(render(w,B));o.write_text(raw);k=int(subprocess.check_output([exe,i,'check',o]));assert k==len(raw.splitlines());return k+n
def job(arg):
    ws,j,k,cap,d=arg
    with (d/f'{j}.hits').open('w')as f:
        for w in ws:
            pr=seek(w,k,cap,d)
            if pr:print(json.dumps([w,'y',pr],separators=(',',':')),file=f,flush=True)
def main():
    name,N,k,cap,workers=sys.argv[1:];ws=sorted(pending(),key=lambda w:hashlib.sha256(('fused57'+w).encode()).digest())[:int(N)]
    from strong57 import inputs
    from regional52 import inherit
    inputs();inherit();d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(ws[i:i+2],i,int(k),int(cap),d) for i in range(0,len(ws),2)]
    with ProcessPoolExecutor(int(workers))as pool:
        for j,_ in enumerate(pool.map(job,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'rounds':int(k),'node_limit':int(cap)}))
if __name__=='__main__':main()
