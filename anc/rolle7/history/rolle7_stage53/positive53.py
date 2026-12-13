from base53 import *
from spectral53 import data,matrices,new_rows,inherit,propose
from scipy.optimize import linprog
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
from prev_certify_new import bracket_certificate
from heights_exact import get_cert
from positive_checks import check_all
import numpy as np,subprocess
W=P.parent/'work53'
def job(args):
    j,items=args;pf=[];qf=[]
    for w,raw in items:
        _,rat,_=json.loads(gzip.decompress(raw));A,E=matrices(w)
        A=np.unique(np.vstack((A,new_rows(w,rat))),axis=0)
        rng=np.random.default_rng(int(w,7)%2**63)
        for t in range(2):
            c=np.ones(27) if t==0 else .3+rng.random(27)*4
            res=linprog(c,A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
            if not res.success:continue
            hull=np.r_[0,np.cumsum(res.x)]
            def roots(d):
                x=hull[[a==d for a in w]];return ' '.join(map(str,(x-x[0])/(x[-1]-x[0])))
            pf.append(w+' '+roots('0'));qf.append(w+' 0 lp '+roots('1')+' 0')
            if t==0:
                rows=[r for r,p in propose(w,res.x)]
                if rows:A=np.vstack([A,*rows])
    found={};raws=0
    with TemporaryDirectory()as d:
        for idx,(records,exe) in enumerate([(pf,'pseek'),(qf,'qseek')]):
            f=Path(d)/'data';o=Path(d)/'raw';f.write_text('\n'.join(records)+'\n')
            subprocess.run([W/exe,f,o],check=True,stderr=subprocess.DEVNULL)
            for line in o.read_text().splitlines():
                w,*ss=line.split();rs=list(map(int,ss));raws+=1
                if idx:c=get_cert(w,rs)
                else:
                    poly=[1]
                    for r in rs:poly=[a-r*b for a,b in zip(poly+[0],[0]+poly)]
                    cert=bracket_certificate(poly,rs[-1],72)
                    c=cert[1] if cert and cert[0]==w else None
                if c:found[w]=c
    return len(pf)+len(qf),raws,found
def run():
    for src,exe in [(S52/'positive.cpp','pseek'),(S49/'smooth49.cpp','qseek')]:
        subprocess.run(['g++','-O3','-std=c++17',src,'-o',W/exe],check=True)
    inherit();ds=data();ws=ordered();total=raw=0;found={}
    with ProcessPoolExecutor(int(sys.argv[1]))as pool:
        for tries,c,r in pool.map(job,[(i,[(w,ds[w]) for w in ws[i::60]]) for i in range(60)]):
            total+=tries;raw+=c;found.update(r)
    recs=[{'word':w,'certificate':c} for w,c in sorted(found.items())];assert check_all(recs)==len(recs)
    (W/'positive.json').write_text(json.dumps({'targets':len(ws),'starts':total,'raw':raw,'witnesses':recs}))
if __name__=='__main__':run()
