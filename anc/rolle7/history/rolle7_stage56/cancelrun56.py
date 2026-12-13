from tracesearch56 import *
from cancel56 import system_c,active
def job_c(arg):
    mode,ws,dir0,cap=arg;trace=mode.startswith('t');b,sel=parse(mode.removeprefix('t'));d=W/dir0/mode;d.mkdir(exist_ok=True);groups=defaultdict(list)
    for w in ws:g,pos=layout(w,b,sel);groups[g].append((w,pos))
    for j,(g,ls) in enumerate(groups.items()):
        n,ps,*_=system_c(g,trace);f=d/(str(j)+'.in');out=f.with_suffix('.proof');sysfile=f.with_suffix('.system')
        with sysfile.open('w')as h:
            print(n,len(ps),file=h)
            for degree,v in ps:print(degree,*v,file=h)
        unique={}
        with f.open('w')as h:
            for w,pos in ls:
                rows=tuple(sorted(active(w,g,pos,trace)))
                if rows in unique:unique[rows].append(w);continue
                unique[rows]=[w];print(w,len(rows),*rows,0,file=h)
        subprocess.run([W/dir0/'cone',sysfile,f,out,str(cap)],check=True)
        members={v[0]:v for v in unique.values()}
        with out.open()as h,f.with_suffix('.hits').open('w')as o:
            for line in h:
                w,k=line.split();raw=''.join(next(h) for i in range(int(k)))
                for t in members[w]:print(json.dumps([t,'d'+mode,raw],separators=(',',':')),file=o)
    return mode
if __name__=='__main__':
    folder,modes,N,workers,budget=sys.argv[1:];ws=words()[:int(N)];d=W/folder;d.mkdir(exist_ok=True)
    if (d/'targets.txt').exists():ws=(d/'targets.txt').read_text().splitlines();assert set(ws)<=set(words())
    src=d/'search.cpp';src.write_text((S55/'cone55.cpp').read_text().replace('k<=7;k++','k<=8;k++'))
    subprocess.run(['g++','-O3','-std=c++17',src,'-o',d/'cone'],check=True);modes=modes.split(',')
    with ProcessPoolExecutor(int(workers))as pool:
        for m in pool.map(job_c,((m,ws,folder,int(budget)) for m in modes)):print(m,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':modes,'limit':int(budget)}))
