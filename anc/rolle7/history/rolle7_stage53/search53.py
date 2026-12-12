from base53 import *
import subprocess,os,numpy as np
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from verify49 import supported
from verify_lp49 import dirs
from shape_bounds50 import vectors
from cross52 import shape_coeff
from regional52 import inherit
from cover49 import domains
from chart_run import halfspaces
from tempfile import TemporaryDirectory
WORK=P.parent/'work53'
def both_shapes():
    ds={}
    for mode in ('regional','harm'):
        for f in sorted((S52/mode).glob('*.gz')):
            with gzip.open(f,'rt')as h:
                for line in h:
                    v=json.loads(line);b=ds.setdefault(v[0],[min(d)*65536 for d in vectors()])
                    for k,n,*_ in v[-1]:b[k]=max(n,b[k])
    return ds
def qbounds():
    ds={}
    for f in [S49/'results/support_bounds.jsonl.gz',S50/'runs/mixed.multipliers.jsonl.gz']:
        with gzip.open(f,'rt')as h:
            for w,rows in map(json.loads,h):
                b=ds.setdefault(w,[min(d)*65536 for d in dirs()])
                for i,n,*_ in rows:b[i]=max(b[i],n)
    return ds
def cross_one(w,rev,sb,qb,folder,binary,depth,budget,check=False,factor=1):
    t,m,ks,boxes=domains(w,*inherit(),check,rev);flip=(t,m)!=signature(w)
    cuts=supported(qb,flip);sc=shape_coeff(sb,flip)
    f=folder/(w+'.in');c=f.with_suffix('.lin');f.write_text(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n')
    c.write_text(''.join(' '.join(map(str,[*r,v*factor]))+'\n' for r,v in sorted(cuts.items())))
    Path(str(c)+'.s').write_text(''.join(' '.join(map(str,r))+'\n' for r in sc))
    for rect in boxes:
        o=f.with_suffix('.out');opts=['independent'] if check else ['search',str(budget)]
        subprocess.run([binary,f,str(depth),o,*opts,*map(str,[x*factor for x in rect]),c],check=True,stderr=subprocess.DEVNULL)
        if o.read_text().split()!=[w]:return False
    return True
def run():
    mode=sys.argv[1];ws=ordered();d=WORK/mode;d.mkdir(exist_ok=True)
    s=both_shapes()
    if mode in ('cross','wide4'):
        q=qbounds();inherit()
        if mode=='wide4':ws=([w for w in ws if open_first(w)]+list(reversed([w for w in ws if not open_first(w)])))[:int(sys.argv[3])]
        tested=set(lines(S52/'runs/cross.targets.gz'));others=set(lines(S52/'runs/cross_extra.targets.gz'))
        def job(w):
            rev=(w in others or (w not in tested and int(w[-8:],7)%2==0))
            with TemporaryDirectory(dir=d)as sub:
                if cross_one(w,rev,s[w],q[w],Path(sub),WORK/('wide' if mode=='wide4' else 'cross_bin'),63 if mode=='wide4' else 60,1600 if mode=='wide4' else 2500,factor=16 if mode=='wide4' else 1):
                    (d/(w+'.yes')).write_text(str(int(rev)))
            return w
        with ThreadPoolExecutor(int(sys.argv[2]))as pool:
            for w in pool.map(job,ws):pass
    else:
        rev=(mode=='fine_b')
        old=set(lines(S52/'runs'/('fine_reg.targets.gz' if rev else 'fine_a.targets.gz')))
        ws=sorted(ws,key=lambda w:(not open_first(w),w in old,hashlib.sha256((mode+w).encode()).digest()))[:int(sys.argv[3])]
        groups=defaultdict(list)
        for w in ws:
            t,q,p,flip=key(w,rev);cs=halfspaces(s[w],flip)
            groups[t].append((q,p,[(*r[:3],r[3]*64) for r in cs]))
        def job(t):
            rows=sorted(groups[t]);f=d/(t+'.in');c=f.with_suffix('.cuts');pr=f.with_suffix('.proof')
            f.write_text(''.join(f'{t} {q} {p}\n' for q,p,cs in rows))
            c.write_text(''.join(f'{t} {q} {p} {len(cs)}\n'+''.join(' '.join(map(str,r))+'\n' for r in cs) for q,p,cs in rows))
            subprocess.run([WORK/'fine',f,pr,'18000','64',c],check=True)
        with ThreadPoolExecutor(int(sys.argv[2]))as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
