from base52 import *
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from chart_run import halfspaces
from shape_bounds50 import vectors
import subprocess,time,os
def chart_binary():
    binary=P/'chart52_standard'
    if not binary.exists():
        temp=P/('chart52_standard.'+str(os.getpid()))
        subprocess.run(['g++','-O3','-std=c++17','-I',str(S49),str(S50/'chart50.cpp'),'-o',str(temp)],check=True)
        os.replace(temp,binary)
    return binary
def load_bounds(new):
    paths=sorted((P/'regional').glob('*.gz')) if new else [S50/'runs/chart.multipliers.jsonl.gz',*sorted((S51/'newlp').glob('*.gz'))]
    rows={}
    for path in paths:
        with gzip.open(path,'rt')as f:
            for w,proof in map(json.loads,f):
                b=[min(d)*65536 for d in vectors()]
                for j,v,*_ in proof:b[j]=v
                rows[w]=b
    return rows
def scan(name,targets,reverse,binary,depth,budget,workers,new,factor):
    dest=P/name;dest.mkdir(exist_ok=True);groups=defaultdict(list);ds=load_bounds(new)
    (P/(name+'.targets')).write_text(''.join(w+'\n' for w in sorted(targets)))
    for w in sorted(targets):
        t,q,p,flip=key(w,reverse);cuts=halfspaces(ds[w],flip)
        groups[t].append((q,p,[(*r[:3],r[3]*factor) for r in cuts]))
    def job(t):
        items=sorted(groups[t]);f=dest/(t+'.in');pr=f.with_suffix('.proof');c=f.with_suffix('.cuts')
        f.write_text(''.join(f'{t} {q} {p}\n' for q,p,rs in items))
        c.write_text(''.join(f'{t} {q} {p} {len(rs)}\n'+''.join(' '.join(map(str,row))+'\n' for row in rs) for q,p,rs in items))
        subprocess.run([binary,f,pr,str(budget),str(depth),c],check=True)
    with ThreadPoolExecutor(workers) as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
    (P/(name+'.done')).touch();print(name,len(targets),flush=True)
def hits(name,reverse):
    bk={key(w,reverse)[:3]:w for w in words()};out=set()
    for f in (P/name).glob('*.proof'):
        for line in f.read_text().splitlines():
            c=line.split()
            if len(c[0])==15:out.add(bk[(c[0],int(c[1]),int(c[2]))])
    return out
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='fine_a':
        while not (P/'grid').exists():time.sleep(2)
        ws=sorted(words(),key=lambda w:hashlib.sha256(w.encode()).digest())[:1100]
        scan(mode,ws,False,P/'grid',62,22000,4,False,64)
    elif mode=='region':
        while not (P/'regional.done').exists():time.sleep(2)
        scan(mode,words(),False,chart_binary(),50,33000,5,True,1)
    elif mode=='reg_rev':
        while not (P/'region.done').exists():time.sleep(2)
        scan(mode,sorted(set(words())-hits('region',False)),True,chart_binary(),51,36000,5,True,1)
