from base54 import *
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from search53 import both_shapes,qbounds,cross_one
from regional52 import inherit
from chart_run import halfspaces
def previous_orientation(w):
    return w in EXTRA or (w not in MIXED and int(w[-8:],7)%2==0)
EXTRA=set(lines(S52/'runs/cross_extra.targets.gz'));MIXED=set(lines(S52/'runs/cross.targets.gz'))
def cross_binary(tmp,check=False):
    src=S52/('replay_cross.cpp' if check else 'cross_chart.cpp')
    s=src.read_text()
    if check:
        old='int mid=(upper[axis]+lower[axis])/2;'
        new='int width=upper[axis]-lower[axis];int bias=((level%2)==0?3:5);int mid=lower[axis]+std::max(1,width*bias/8);'
    else:
        old='int mid=(L[axis]+H[axis])/2;'
        new='int width=H[axis]-L[axis];int bias=((level%2)==0?3:5);int mid=L[axis]+std::max(1,width*bias/8);'
        s=s.replace('nodes>=3000','nodes>=5200')
    assert old in s;s=s.replace(old,new);f=tmp/('crosscheck.cpp' if check else 'crosssearch.cpp');f.write_text(s)
    exe=f.with_suffix('');subprocess.run(['g++','-O3','-std=c++17',f,'-o',exe],check=True);return exe
def fine_binary(tmp):
    d=tmp/'fine_src';d.mkdir(exist_ok=True)
    for n in ('average49.cpp','average_check49.cpp','grid.cpp'):
        s=(S52/'fine'/n).read_text()
        if n=='grid.cpp':
            s=s.replace('"../int192.h"','"int192.h"')
            old='int m=(lo[j]+hi[j])/2;';assert old in s
            s=s.replace(old,'int m=lo[j]+std::max(1,(hi[j]-lo[j])*(k%2?5:3)/8);')
        (d/n).write_text(s)
    obj=tmp/'int192.o';exe=tmp/'finebin'
    subprocess.run(['gcc','-flto','-O3','-std=gnu2x','-c',S52/'int192.c','-o',obj],check=True)
    subprocess.run(['g++','-flto','-O3','-std=c++17','-I',S49,'-I',S52,d/'grid.cpp',obj,'-o',exe],check=True);return exe
def fine(workers,n):
    d=W/'fine';d.mkdir(exist_ok=True);binary=fine_binary(W);ds=both_shapes()
    prev=set(lines(S52/'runs/fine_reg.targets.gz'))
    ws=sorted(ordered('fine54'),key=lambda w:(not open_first(w),w in prev))[:n]
    groups=defaultdict(list)
    for w in ws:
        t,q,p,rev=key(w,True);cs=halfspaces(ds[w],rev);groups[t].append((q,p,[(*r[:3],r[3]*64) for r in cs]))
    def job(t):
        items=sorted(groups[t]);f=d/(t+'.in');c=f.with_suffix('.cuts');pr=f.with_suffix('.proof')
        f.write_text(''.join(f'{t} {q} {p}\n' for q,p,cs in items))
        c.write_text(''.join(f'{t} {q} {p} {len(cs)}\n'+''.join(' '.join(map(str,row))+'\n' for row in cs) for q,p,cs in items))
        subprocess.run([binary,f,pr,'14500','65',c],check=True)
    with ThreadPoolExecutor(workers)as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
def cross(workers,n):
    d=W/'cross';d.mkdir(exist_ok=True);binary=cross_binary(W);ds=both_shapes();qb=qbounds();inherit();ws=ordered('cross54')[:n]
    def job(w):
        rev=not previous_orientation(w)
        with TemporaryDirectory(dir=d)as sub:
            if cross_one(w,rev,ds[w],qb[w],Path(sub),binary,64,1600):(d/(w+'.yes')).write_text(str(int(rev)))
    with ThreadPoolExecutor(workers)as pool:
        for i,_ in enumerate(pool.map(job,ws)):
            if (i+1)%500==0:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':{'fine':fine,'cross':cross}[sys.argv[1]](int(sys.argv[2]),int(sys.argv[3]))
