from base54 import *
from search53 import both_shapes,qbounds,cross_one
from harmonic52 import new_rows
from spectral53 import data
from regional52 import matrices,inherit
from cover49 import domains
from chart_run import halfspaces
from order50 import shape
from allmarkers53 import save_rows
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
import subprocess,numpy as np
from partial54 import emit
def crossbin(tmp,check=False):
    src=(S52/('replay_cross.cpp' if check else 'cross_chart.cpp')).read_text()
    k=src.index('std::vector<std::array<long long,5>>');src=src[:k]+('#include "hybrid_check.hpp"\n' if check else '#include "hybrid.hpp"\n')+src[k:]
    if check:
        src=src.replace('readShape(argv[9]);','loadCover54(argv[9]);readShape(argv[9]);')
        k='if(shapeReject(tail,low,high))return;';src=src.replace(k,k+'if(level%3==0&&!survives54(low,high))return;')
    else:
        src=src.replace('readShape(argv[10]);','loadCover54(argv[10]);readShape(argv[10]);')
        k='if(shapeReject(tail,l,u))return;';src=src.replace(k,k+'if(level%3==0&&!covered54(makeQuery54(l,u,tail)))return;').replace('nodes>=3000','nodes>=5200')
    f=tmp/('jointcheck.cpp' if check else 'jointgen.cpp');f.write_text(src);exe=f.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17','-I',P,f,'-o',exe],check=True);return exe
def genitem(args):
    w,buf,sb,qb,rev,dep,mode=args;_,raw,rules=json.loads(gzip.decompress(buf));A,E=matrices(w)
    A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0)
    t,m,ks,boxes=domains(w,*inherit(),False,rev);flip=(t,m)!=signature(w);s=shape(w[::-1] if flip else w)
    out=W/mode
    with TemporaryDirectory(dir=out)as d:
        d=Path(d);lin=d/(w+'.lin');save_rows(w,flip,A,E,Path(str(lin)+'.x'));f=d/'plan';c=d/'scuts';pr=d/'tree'
        f.write_text(' '.join(map(str,s))+'\n');cs=halfspaces(sb,flip);c.write_text(' '.join(map(str,[*s,len(cs)]))+'\n'+''.join(' '.join(map(str,r))+'\n' for r in cs))
        subprocess.run([W/'partialgen',f,pr,'200000',str(dep),c,lin,str(lin)+'.cells'],check=True)
        ok=cross_one(w,rev,sb,qb,d,W/'jointgen',62,2100)
        if ok:
            (out/(w+'.json')).write_text(json.dumps({'word':w,'reverse':rev,'cells':Path(str(lin)+'.cells').stat().st_size//1680}))
            (out/(w+'.tree.gz')).write_bytes(gzip.compress(pr.read_bytes(),mtime=0))
    return w,ok
def run():
    mode=sys.argv[1];ws=ordered(mode)[:int(sys.argv[2])];d=W/mode;d.mkdir(exist_ok=True)
    emit(W);crossbin(W);inherit();ds=data();sb=both_shapes();qb=qbounds()
    with ProcessPoolExecutor(int(sys.argv[3]))as pool:
        for i,r in enumerate(pool.map(genitem,((w,ds[w],sb[w],qb[w],int(w[-8:],7)%2==0,int(sys.argv[4]),mode) for w in ws),chunksize=1)):
            if (i+1)%50==0:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
