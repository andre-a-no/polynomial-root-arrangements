from base54 import *
from search53 import both_shapes,qbounds,shape_coeff
from verify49 import supported
from cover49 import domains
from regional52 import inherit
from order50 import shape
from chart_run import halfspaces
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
from qpartial54 import emit as qemit
import subprocess,numpy as np
def sbin(tmp,check=False,fine=False):
    src=(S52/'fine'/('replay_grid.cpp' if check else 'grid.cpp') if fine else S50/('replay_chart.cpp' if check else 'chart50.cpp')).read_text()
    code=(P/('check_backclip.hpp' if check else 'backclip.hpp')).read_text()
    n=2**22 if fine else 65536;code=f'constexpr int SC54={n};\n'+code
    k=src.index('using LinearRow=');src=src[:k]+code+'\n'+src[k:]
    if check:
        src=src.replace('readRows(argv[3]);','readZones(argv[4],argv[5]);readRows(argv[3]);')
        old='if(!tighten(lo,hi))';assert old in src;src=src.replace(old,'if(!tighten(lo,hi)||!zoneClip(lo,hi))')
    else:
        src=src.replace('readRows(argv[5]);','readZones(argv[6],argv[7]);readRows(argv[5]);')
        token='if(!narrow(lo,hi)){proof.push_back({5});return true;}';assert token in src
        src=src.replace(token,token+"""
        std::array<int,5> a={0,lo[0],lo[1],lo[2],SC54},b={0,hi[0],hi[1],hi[2],SC54};
        if(!zoneClip(a,b)){proof.push_back({5});return true;}
        for(int i=0;i<3;i++){lo[i]=a[i+1];hi[i]=b[i+1];}
""")
    stem=('backcheck' if check else 'backgen')+('fine' if fine else '')
    folder=tmp/(stem+'src');folder.mkdir(exist_ok=True)
    flags=[]
    if fine:
        for name in ['average49.cpp','average_check49.cpp']:(folder/name).write_bytes((S52/'fine'/name).read_bytes())
        src=src.replace('"../wide.hpp"','"wide.hpp"').replace('"../int192.h"','"int192.h"')
        if check:flags=['-lgmpxx','-lgmp']
        else:
            obj=tmp/(stem+'.o');subprocess.run(['gcc','-flto','-O3','-std=gnu2x','-c',S52/'int192.c','-o',obj],check=True);flags=['-flto',obj]
    f=folder/'box.cpp';f.write_text(src);exe=tmp/stem
    subprocess.run(['g++','-O3','-std=c++17','-I',S49,'-I',S52,f,*flags,'-o',exe],check=True);return exe
def qcells(w,rev,sb,qb,tmp,bin1,bin2,depth,audit=False):
    t,m,ks,boxes=domains(w,*inherit(),audit,rev);flip=(t,m)!=signature(w)
    lin=tmp/'q.lin';c=supported(qb,flip);lin.write_text(''.join(' '.join(map(str,[*r,v]))+'\n' for r,v in sorted(c.items())))
    Path(str(lin)+'.s').write_text(''.join(' '.join(map(str,r))+'\n' for r in shape_coeff(sb,flip)))
    f=tmp/'q.in';f.write_text(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n')
    raw=Path(str(lin)+'.raw');combined=[]
    for binary,opts in [(bin1,['search','0']),(bin2,['independent'])]:
        raw.write_bytes(b'')
        for rect in boxes:subprocess.run([binary,f,str(depth),tmp/'q.out',*opts,*map(str,rect),lin],check=True,stderr=subprocess.DEVNULL)
        a=np.fromfile(raw,dtype=np.int32).reshape(-1,210,2)
        for group in np.array_split(a,min(96,len(a))) if len(a) else []:
            combined.append(np.stack((group[:,:,0].min(axis=0),group[:,:,1].max(axis=0)),axis=-1))
    arr=np.unique(np.asarray(combined,dtype=np.int32).reshape(-1,420),axis=0)
    arr.tofile(Path(str(lin)+'.cells'))
    return lin,flip,len(arr)
def run():
    mode=sys.argv[1];fine=mode=='backfine';d=W/mode;d.mkdir(exist_ok=True)
    if fine:ws=sorted(ordered(mode),key=lambda w:(not open_first(w),w in set_before()))[:int(sys.argv[2])]
    else:ws=ordered(mode)[:int(sys.argv[2])]
    tmp=W/(mode+'_bin');tmp.mkdir(exist_ok=True);q1=qemit(tmp);q2=qemit(tmp,True);binary=sbin(tmp,False,fine)
    inherit();ds=both_shapes();qb=qbounds()
    def job(w):
        rev=bool(int(w[-7:],7)%2) if not fine else not bool(int(w[-7:],7)%2)
        with TemporaryDirectory(dir=d)as dd:
            sub=Path(dd);lin,flip,num=qcells(w,rev,ds[w],qb[w],sub,q1,q2,int(sys.argv[4]));ow=w[::-1] if flip else w
            s=shape(ow);f=sub/'input';c=sub/'cuts';pr=sub/'proof';cs=halfspaces(ds[w],flip)
            f.write_text(' '.join(map(str,s))+'\n')
            c.write_text(' '.join(map(str,[*s,len(cs)]))+'\n'+''.join(' '.join(map(str,[*r[:3],r[3]*(64 if fine else 1)]))+'\n' for r in cs))
            subprocess.run([binary,f,pr,'10500' if fine else '14000','62' if fine else '53',c,lin,ow],check=True)
            if pr.stat().st_size:
                (d/(w+'.tree.gz')).write_bytes(gzip.compress(pr.read_bytes(),mtime=0))
                (d/(w+'.json')).write_text(json.dumps({'word':w,'reverse':rev,'cells':num}))
    with ThreadPoolExecutor(int(sys.argv[3]))as pool:
        for i,_ in enumerate(pool.map(job,ws)):
            if (i+1)%100==0:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
from functools import lru_cache
@lru_cache(maxsize=1)
def set_before():return set(lines(S53/'runs/fine_a.targets.gz'))
if __name__=='__main__':run()
