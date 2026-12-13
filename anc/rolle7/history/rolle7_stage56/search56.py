from base56 import *
from model56 import layout,parse,name,build,constraints
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import subprocess
def chart_modes(layers):
    if len(layers)==1:yield layers[0],();return
    first,*other=layers
    def selections(j,sel):
        if j==len(other):yield first,tuple(sel);return
        d=other[j];n=(other[j-1] if j else first)-d
        for ranks in combinations(range(7-d),n):yield from selections(j+1,[*sel,(d,ranks)])
    yield from selections(0,[])
def rootsig(w):return [tuple(w[:i].count(str(k)) for k in range(7)) for i in range(len(w))]
def catalog(ws,modes):
    groups=defaultdict(lambda:defaultdict(list));sigs={w:rootsig(w) for w in ws}
    for b,sel in modes:
        m=name(b,sel)
        for w in ws:
            geom,pos=layout(w,b,sel);sig=tuple(sigs[w][i] for i in pos)
            groups[geom][sig].append((w,m))
    return groups
def binary(out):
    exe=out/'cone';subprocess.run(['g++','-std=c++17','-O3',S55/'cone55.cpp','-o',exe],check=True);return exe
def job(args):
    folder,geom,classes,j,cap=args;d=W/folder;f=d/(str(j)+'.in');o=f.with_suffix('.proof');sysfile=f.with_suffix('.system')
    n,reg,*_=build(geom)
    with sysfile.open('w')as h:
        print(n,len(reg.data),file=h)
        for deg,v in reg.data:print(deg,*v,file=h)
    cl=list(classes.values())
    with f.open('w')as h:
        for i,members in enumerate(cl):
            w,m=members[0];g,pos=layout(w,*parse(m));assert g==geom;ids=constraints(w,geom,pos);print(i,len(ids),*sorted(ids),0,file=h)
    subprocess.run([d/'cone',sysfile,f,o,str(cap)],check=True)
    with o.open()as h,f.with_suffix('.hits').open('w')as out:
        for line in h:
            idx,size=line.split();raw=''.join(next(h) for i in range(int(size)))
            for w,m in cl[int(idx)]:print(json.dumps([w,m,raw],separators=(',',':')),file=out)
    return len(cl)
def run():
    folder,layers,sz,nworkers,cap=sys.argv[1:];ws=words();d=W/folder;d.mkdir(exist_ok=True);binary(d);modes=[]
    for cp in layers.split(','):
        if '_' in cp:modes.append(parse(cp))
        else:modes.extend(chart_modes(list(map(int,cp))))
    if sz!='all':
        fs={r['tail'] for r in csv.DictReader((S55/'results/derivative_families.tsv').open(),delimiter='\t') if r['status55']=='unresolved'}
        ws=sorted(ws,key=lambda w:(not any(signature(z)[0] in fs for z in (w,w[::-1])),hashlib.sha256((folder+w).encode()).digest()))[:int(sz)]
    g=catalog(ws,modes);print(len(ws),len(modes),sum(map(len,g.values())),len(g),flush=True)
    jobs=[(folder,geom,cs,i,int(cap)) for i,(geom,cs) in enumerate(sorted(g.items(),key=lambda z:-len(z[1])))]
    with ProcessPoolExecutor(int(nworkers))as pool:
        for i,n in enumerate(pool.map(job,jobs)):
            if (i+1)%10==0:print(i+1,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':[name(b,s) for b,s in modes],'classes':sum(map(len,g.values())),'geometries':len(g),'limit':int(cap)}))
if __name__=='__main__':run()
