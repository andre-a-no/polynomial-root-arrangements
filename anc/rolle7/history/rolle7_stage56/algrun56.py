from crossrun56 import *
from algebraic56 import system_a,context,candidates,difference
def alg_job(arg):
    mode,ws,dir0,cap=arg;reverse=mode.startswith('r');b,sel=parse(mode.removeprefix('r'));ws=[w[::-1] for w in ws] if reverse else ws;d=W/dir0/mode;d.mkdir(exist_ok=True);groups=defaultdict(list)
    for w in ws:g,pos=layout(w,b,sel);groups[g].append((w,pos))
    for j,(g,ls) in enumerate(groups.items()):
        n,base,*_=build(g);_,alg,*_=system_a(g);reg=Registry(n);reg.data=base.data.copy();reg.lookup=base.lookup.copy()
        local={}
        for i,(deg,v) in enumerate(alg.data,1):
            if (deg,v) not in reg.lookup:
                idx=len(reg.data)+1;reg.data.append((deg,v));reg.lookup[deg,v]=idx;reg.lookup[deg,tuple(-z for z in v)]=-idx
            local[i]=reg.lookup[deg,v];local[-i]=-local[i]
        file=d/(str(j)+'.in');out=file.with_suffix('.proof');sysfile=file.with_suffix('.system');members={};cache={};selection={}
        for w,pos in ls:
            baseids=constraints(w,g,pos);plain,sg=context(w,g,pos);extra={}
            for i in sorted(plain):extra[local[i]]=['s',i]
            for lo,hi in candidates(g,sg):
                if (lo,hi) not in cache:cache[lo,hi]=reg.add(difference(g,lo,hi),6)
                k=cache[lo,hi]
                if k:extra[k]=['a',lo,hi]
            ids=tuple(sorted(set(extra)|baseids));members.setdefault(ids,[]).append(w);selection[w]=extra
        with sysfile.open('w')as h:
            print(n,len(reg.data),file=h)
            for degree,v in reg.data:print(degree,*v,file=h)
        with file.open('w')as h:
            for ids,ls0 in members.items():print(ls0[0],len(ids),*ids,0,file=h)
        subprocess.run([W/dir0/'cone',sysfile,file,out,str(cap)],check=True)
        M={v[0]:v for v in members.values()}
        with out.open()as h,file.with_suffix('.hits').open('w')as o:
            for line in h:
                w,k=line.split();raw=''.join(next(h) for i in range(int(k)));used={int(s) for l in raw.splitlines() for p in [l.split()] if p[0]!='B' for s in (p[1:2] if p[0]=='L' else p[1:3])}
                for t in M[w]:
                    hdr={str(i):selection[t][i] for i in used if i in selection[t]};print(json.dumps([t[::-1] if reverse else t,('ra' if reverse else 'a')+mode.removeprefix('r'),json.dumps(hdr,separators=(',',':'))+'\n'+raw],separators=(',',':')),file=o)
    return mode
if __name__=='__main__':
    folder,modes,N,workers,budget=sys.argv[1:];ws=words()[:int(N)];d=W/folder;d.mkdir(exist_ok=True)
    if (d/'targets.txt').exists():ws=(d/'targets.txt').read_text().splitlines();assert set(ws)<=set(words())
    subprocess.run(['g++','-O3','-std=c++17',S55/'cone55.cpp','-o',d/'cone'],check=True);modes=modes.split(',')
    with ProcessPoolExecutor(int(workers))as pool:
        for m in pool.map(alg_job,((m,ws,folder,int(budget)) for m in modes)):print(m,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':modes,'limit':int(budget)}))
