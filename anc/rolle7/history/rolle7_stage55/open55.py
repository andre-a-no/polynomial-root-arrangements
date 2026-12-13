"""All root-rank choices in the quadratic and cubic charts for the 48 open families."""
from base55 import *
from mixed55 import layout,cuts,constraints,systemfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import subprocess
def job(arg):
    base,g,classes,j,cap=arg;d=W/'openwide';f=d/(str(j)+'.in');o=f.with_suffix('.proof');sysfile=f.with_suffix('.system');systemfile(base,g,sysfile)
    groups={}
    with f.open('w')as h:
        for i,members in enumerate(classes.values()):
            w,flip,r=members[0];word=w[::-1] if flip else w;ids=constraints(word,base,r);cs=cuts(word,base,r,[],[]);key=str(i);groups[key]=members
            print(key,len(ids),*ids,len(cs),*(v for row in cs for v in row),file=h)
    subprocess.run([W/'mixbin',sysfile,f,o,str(cap)],check=True)
    with o.open()as h,f.with_suffix('.hits').open('w')as out:
        for line in h:
            idx,n=line.split();raw=''.join(next(h) for i in range(int(n)))
            for w,flip,r in groups[idx]:print(json.dumps([w,('y' if flip else '')+'m'+str(base)+'_'+''.join(map(str,r)),raw]),file=out)
    return len(groups)
def run():
    d=W/'openwide';d.mkdir(exist_ok=True);ws=[w for w in words() if base54.open_first(w)];assert len(ws)==190
    subprocess.run(['g++','-O3','-std=c++17',P/'cone55.cpp','-o',W/'mixbin'],check=True);todo=defaultdict(lambda:defaultdict(list))
    for w in ws:
        for flip in (False,True):
            v=w[::-1] if flip else w;prefix=[tuple(v[:i].count(str(k)) for k in range(7)) for i in range(len(v))]
            for base in (4,5):
                for r in product(*(range(7-d) for d in range(base-1,1,-1))):
                    geo,ps=layout(v,base,r);sign=tuple(prefix[i] for i in ps);todo[base,geo][sign].append((w,flip,r))
    records=[(base,g,cs,j,int(sys.argv[2])) for j,((base,g),cs) in enumerate(todo.items())]
    with ProcessPoolExecutor(int(sys.argv[1]))as pool:
        total=sum(pool.map(job,records))
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n');print(len(ws),total,len(todo),flush=True)
if __name__=='__main__':run()
