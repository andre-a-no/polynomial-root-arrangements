"""Combine eight certified slices of each five-point endpoint cluster with the full cover."""
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from dynamic import rules,cutoff,dictionary
from regions import project,independent_projection
from family48 import R,parent_inside
from prev_restore44 import signature
import subprocess
N=65536
def strips(rows):
    out=defaultdict(set)
    for line in rows:
        j,t,m=line.split();out[t,int(m)].add(int(j))
    return out
def allowed(w,ks,db,old,check=False):
    key=(independent_projection if check else project)(w,0,5)
    forbidden=db.get(key,set());low=int(N*cutoff(w,ks,old))
    if not check:
        out=[]
        for i in range(8):
            lo=max(low,i*N//8);hi=(i+1)*N//8
            if i in forbidden or lo>=hi:continue
            if out and out[-1][1]==lo:out[-1]=(out[-1][0],hi)
            else:out.append((lo,hi))
        return out
    # Subtract certified closed intervals from a conservative closed cover.
    out=[(low,N)]
    for i in sorted(forbidden):
        a,b=i*N//8,(i+1)*N//8;split=[]
        for x,y in out:
            if x<min(y,a):split.append((x,min(y,a)))
            if max(x,b)<y:split.append((max(x,b),y))
        out=split
    return out
def domains(w,reg,old,db,check=False):
    t,m=min(signature(w),signature(w[::-1]));left=w if (t,m)==signature(w) else w[::-1]
    ks=rules(left,reg,check)
    left_segments=allowed(left,ks[-2],db,old,check)
    right_segments=allowed(left[::-1],ks[-1],db,old,check)
    return t,m,ks,[(a,b,N-d,N-c) for (a,b),(c,d) in product(left_segments,right_segments) if b+d>N]
def run(rows,reg,old,db,dest,binary,depth,budget,workers,check=False):
    groups=defaultdict(list);dest=Path(dest);dest.mkdir(exist_ok=True,parents=True)
    for w in rows:
        t,m,ks,domains4=domains(w,reg,old,db,check)
        for corners in domains4:groups[t,*corners].append((w,m,ks))
    def job(key):
        t,*co=key;name='_'.join(map(str,key));f=dest/(name+'.in');out=dest/(name+'.out')
        rs=groups[key];f.write_text(''.join(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n' for w,m,ks in rs))
        cmd=[binary,f,str(depth),out,'independent' if check else 'search']
        if not check:cmd.append(str(budget))
        cmd+=list(map(str,co))
        with (dest/(name+'.log')).open('w') as stream:subprocess.run(cmd,check=True,stderr=stream)
        proved=set(out.read_text().split());targets={r[0] for r in rs}
        assert proved<=targets
        if check:assert targets==proved
        return targets-proved
    still=set()
    with ThreadPoolExecutor(workers) as pool:
        for rest in pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))):still.update(rest)
    v=sorted(set(rows)-still);(dest/'accepted.txt').write_text(''.join(w+'\n' for w in v))
    print(dest,len(rows),len(groups),len(v),flush=True);return v
if __name__=='__main__':
    import time
    while not (R/'bands/done').exists():time.sleep(2)
    reg=dictionary((R/'regional/verified.tsv').read_text().splitlines());db=strips((R/'bands/verified.tsv').read_text().splitlines());old=parent_inside(R.parent/'input48/rolle7_stage47')
    base=set((R/'base.txt').read_text().splitlines())
    previous={w for name in ['scan','main','richer','contract'] for p in (R/name).glob('*.out') for w in p.read_text().split()}
    rows=[]
    for w in sorted(base-previous):
        if domains(w,reg,old,db)[3]!=domains(w,reg,old,{})[3]:rows.append(w)
    (R/'strips.txt').write_text(''.join(w+'\n' for w in rows))
    v=run(rows,reg,old,db,R/'strips',R/'strips48',54,1800,6)
    run(v,reg,old,db,R/'strips_verified',R/'strips_check48',54,0,6,True)
