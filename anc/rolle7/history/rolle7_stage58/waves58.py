from base58 import *
from graphcheck58 import marked,factored
from pathlib import Path
from search58 import search
from collections import Counter
import subprocess
def replay(w,p,k,full):
    kind=p[0]
    if kind=='mixed':
        from mixedcheck58 import replay as cm
        return cm(w,*p[1:],k,full)
    if kind=='integral':
        _,spec,a=p;return marked(w,[],spec[-1],{'integral':spec},a,k,full,set())
    if kind=='shape':
        _,z,g,a=p;return marked(w,[],g,z,a,k,full,set())
    if kind=='multi':
        _,v,g,a=p;return marked(w,v,g,None,a,k,full,set())
    if kind in ('factor','move'):
        _,mask,g=p;return factored(w,mask,g,k,full,set(),kind=='move')
    if kind=='old':
        from graph57 import reach
        _,m,i,sg=p;return reach(w,'derivative',m,i,sg,k,full)
    if kind=='pin':
        from pincheck58 import check
        return check(w,p,k,full)
    raise ValueError(kind)
def import_hits(rows,group,shapes):
    pool={}
    for raw in rows:
        t=raw.split();w=t[0]
        if group=='mixed':
            z,g=shapes[t[1]];arg=['mixed',z,g,list(map(int,t[4:]))]
        elif group=='integral':arg=['integral',shapes[int(t[1][1:])],list(map(int,t[4:]))]
        elif group=='shape':
            z,g=shapes[t[1]];arg=['shape',z,g,list(map(int,t[4:]))]
        elif group=='multi':arg=['multi',list(map(int,t[1])),int(t[2]),list(map(int,t[4:]))]
        elif group=='factor':arg=['factor',int(t[1]),int(t[2])]
        elif group=='move':arg=['move',int(t[1]),1]
        elif group=='pin':arg=['pin',int(t[1]),[[int(i),int(j)] for i,j in zip(t[3::2],t[4::2])]]
        pool.setdefault(w,[]).append(arg)
    return pool
def files(fs):return [z for f in fs for z in f.read_text().splitlines() if z]
def merge(a,b):
    for w,l in b.items():a.setdefault(w,[]).extend(l)
def filterwave(pool,k,ws):
    full=ws|{w[::-1] for w in ws};wave={}
    for w,candidates in sorted(pool.items()):
        if w not in ws:continue
        for p in candidates:
            n=replay(w,p,k,full)
            if n>0:wave[w]=[p,n];break
    return wave
def fresh(i,k,ws,shape,fullrun=True):
    d=WORK/f'wave{i}';d.mkdir(exist_ok=True);data=d/'data';data.write_text(datafile(k,ws));pool={}
    for mode,name in [('factor','factors'),('move','translate')]:
        with data.open()as f:raw=subprocess.check_output([WORK/name],stdin=f,text=True)
        merge(pool,import_hits(raw.splitlines(),mode,shape))
    from derpath57 import reach
    full=ws|{w[::-1] for w in ws}
    for w in ws-pool.keys():
        for m in (4,5,6):
            for g in (-1,1):
                if reach(w,m,g,k,full):
                    pool[w]=[['old',m,0,g]];break
            if w in pool:break
    search(WORK/'shape',data,WORK/'shape_data',d/'shapes',435,350,582114+i,7)
    merge(pool,import_hits(files((d/'shapes').glob('*.log')),'shape',shape))
    search(WORK/'shape',data,WORK/'drop.dat',d/'drops',435,400,581916+i,7)
    merge(pool,import_hits(files((d/'drops').glob('*.log')),'shape',shape))
    search(WORK/'partition3',data,WORK/'modes_all',d/'multi',80,500,583615+i,7)
    merge(pool,import_hits(files((d/'multi').glob('*.log')),'multi',shape))
    integrals=json.loads((WORK/'integrals.json').read_text())
    search(WORK/'shape',data,WORK/'integrals.dat',d/'integrals',300,600,58123+i,7)
    merge(pool,import_hits(files((d/'integrals').glob('*.log')),'integral',integrals))
    search(WORK/'mixed',data,WORK/'mixed.dat',d/'mixed',50,400,580420+i,7)
    merge(pool,import_hits(files((d/'mixed').glob('*.log')),'mixed',shape))
    from pinsearch import search as pin
    pin(WORK/'pins',data,d/'pins',7,582561+i,400)
    merge(pool,import_hits(files((d/'pins').glob('*.log')),'pin',shape))
    return pool
def main():
    known,base=dataset();shape=json.loads((WORK/'shapes.json').read_text())
    shape.update(json.loads((WORK/'drop.json').read_text()))
    ws=base;waves=[];pool={}
    for g,fs in [('shape',(WORK/'h0').glob('*.log')),('shape',(WORK/'drop0').glob('*.log')),('multi',(WORK/'dp2').glob('*.log')),('factor',[WORK/'factors.first']),('move',[WORK/'translate.first']),('multi',WORK.glob('multi0.*'))]:
        merge(pool,import_hits(files(fs),g,shape))
    ints=json.loads((WORK/'integrals.json').read_text())
    merge(pool,import_hits(files((WORK/'int0').glob('*.log')),'integral',ints))
    merge(pool,import_hits(files((WORK/'mix0').glob('*.log')),'mixed',shape))
    merge(pool,import_hits(files((WORK/'pin0').glob('*.log')),'pin',shape))
    i=0
    while True:
        wave=filterwave(pool,known,ws)
        if i and not wave:break
        waves.append(wave);ws=ws-wave.keys()
        print('wave',i+1,len(wave),Counter(p[0] for p,n in wave.values()),flush=True)
        (WORK/'waves58.json').write_text(json.dumps(waves))
        i+=1;pool=fresh(i,known,ws,shape)
if __name__=='__main__':main()
