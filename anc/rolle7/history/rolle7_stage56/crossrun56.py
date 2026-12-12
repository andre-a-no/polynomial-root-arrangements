from base56 import *
from model56 import parse,layout,build,Registry,constraints
from cross56 import signs,nominate,inequality,form
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import subprocess
def job(arg):
    mode,ws,dir0,cap=arg;b,sel=parse(mode);d=W/dir0/mode;d.mkdir(exist_ok=True);groups=defaultdict(list)
    for w in ws:g,pos=layout(w,b,sel);groups[g].append((w,pos))
    for j,(g,ls) in enumerate(groups.items()):
        n,base,*_=build(g);N=len(base.data);reg=Registry(n);reg.data=base.data.copy();reg.lookup=base.lookup.copy()
        file=d/(str(j)+'.in');out=file.with_suffix('.proof');sysfile=file.with_suffix('.system');members={};cache={};selection={}
        for w,pos in ls:
            # All control signs and relative ranks depend only on these jets.
            sig=tuple(tuple(w[:i].count(str(l)) for l in range(7)) for i in pos)
            if sig in members:members[sig].append(w);continue
            members[sig]=[w];sg,order=signs(w,g,pos);extra={}
            for lo,hi in nominate(g,sg):
                key=lo,hi,tuple(int(order[i-len(sg)+len(order)]) for i in (lo,hi) if i>=len(sg)-len(order))
                if key not in cache:
                    deg,poly=inequality(g,lo,hi,order);cache[key]=reg.add(poly,deg)
                k=cache[key]
                if k:extra[k]=(lo,hi)
            selection[w]=sorted(set(extra)|constraints(w,g,pos)),extra
        with sysfile.open('w')as h:
            print(n,len(reg.data),file=h)
            for degree,v in reg.data:print(degree,*v,file=h)
        with file.open('w')as h:
            for w,(ids,_) in selection.items():print(w,len(ids),*ids,0,file=h)
        subprocess.run([W/dir0/'cone',sysfile,file,out,str(cap)],check=True)
        M={v[0]:v for v in members.values()}
        with out.open()as h,file.with_suffix('.hits').open('w')as o:
            for line in h:
                w,k=line.split();raw=''.join(next(h) for i in range(int(k)));used={int(s) for l in raw.splitlines() for p in [l.split()] if p[0]!='B' for s in (p[1:2] if p[0]=='L' else p[1:3])}
                mappings={str(i):selection[w][1][i] for i in used if i in selection[w][1]}
                for t in M[w]:print(json.dumps([t,'x'+mode,json.dumps(mappings,separators=(',',':'))+'\n'+raw],separators=(',',':')),file=o)
        form.cache_clear()
    return mode
def run():
    folder,modes,N,workers,budget=sys.argv[1:];ws=words()[:int(N)];d=W/folder;d.mkdir(exist_ok=True)
    src=d/'search.cpp';src.write_text((S55/'cone55.cpp').read_text().replace('k<=7;k++','k<=8;k++'))
    subprocess.run(['g++','-O3','-std=c++17',src,'-o',d/'cone'],check=True)
    modes=modes.split(',')
    with ProcessPoolExecutor(int(workers))as pool:
        for m in pool.map(job,((m,ws,folder,int(budget)) for m in modes)):print(m,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':modes,'limit':int(budget)}))
if __name__=='__main__':run()
