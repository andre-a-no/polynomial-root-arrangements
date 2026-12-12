from base55 import *
from rational55 import marker_positions,colorkey
from descartes55 import interval
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import subprocess
def system(w,ranks):
    pos=marker_positions(w,ranks);lo=set();hi=set();sig=set();count=[]
    for a,b in combinations(sorted(range(8),key=pos.__getitem__),2):
        sa,sb=pos[a],pos[b];f=interval(w,sa,sb)
        for deg in (3,4,5):
            d=7-deg;inside=w[sa+1:sb].count(str(d))
            if inside:count.append((deg,a,b,inside))
            for i,s in enumerate(f[d]):
                if s in (1,-1):sig.add((deg,a,b,s*(1+i)))
        for i,s in enumerate(f[1]):
            if s in (1,-1):(hi if s>0 else lo).add((a,b,i,i+1))
        for i,s in enumerate(f[0]):
            for j in range(i+1,8):
                t=f[0][j]
                if s!=2 and t!=2 and s*t<=0 and s!=t:(hi if t>s else lo).add((a,b,i,j))
    return pos,tuple(sorted(lo)),tuple(sorted(hi)),tuple(sorted(sig)),tuple(count)
def job(arg):
    mode,ranks,ws,limit,part=arg;d=W/mode;f=d/f'{part}.in';o=f.with_suffix('.proof')
    with f.open('w')as h:
        for w in ws:
            pos,*arrays=system(w,ranks);print(w,*pos,*(v for arr in arrays for v in (len(arr),*(i for r in arr for i in r))),file=h)
    subprocess.run([W/'cubebin',f,o,str(limit)],check=True)
def run():
    subprocess.run(['g++','-O3','-std=c++17',P/'cube55.cpp','-o',W/'cubebin'],check=True)
    jobs=[];modes=sys.argv[1].split(',');n=int(sys.argv[2]);parts=int(sys.argv[3])
    for m in modes:
        ranks=tuple(map(int,m[1:]));d=W/m;d.mkdir(exist_ok=True);ws=ordered(m)[:n];ds={}
        for w in ws:ds.setdefault(colorkey(w,ranks),[]).append(w)
        classes={v[0]:v for v in ds.values()};(d/'classes.json.gz').write_bytes(gzip.compress(json.dumps(classes,separators=(',',':')).encode(),mtime=0))
        for i in range(parts):jobs.append((m,ranks,list(classes)[i::parts],int(sys.argv[4]),i))
    with ProcessPoolExecutor(parts)as pool:
        for i,_ in enumerate(pool.map(job,jobs)):print(i+1,len(jobs),flush=True)
    for m in modes:(W/m/'targets.txt').write_text('\n'.join(sorted(ordered(m)[:n]))+'\n')
if __name__=='__main__':run()
