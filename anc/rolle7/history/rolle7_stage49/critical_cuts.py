from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import math,subprocess
from cover49 import domains,signature
N=65536
def directions():
    ds=set()
    for a in range(5):
        for b in range(a,5):
            if b-a<4:ds.add(tuple(int(a<=i<=b) for i in range(5)))
        for b in range(5):
            if a!=b:
                for k in (1,2,4):ds.add(tuple((k if i==a else -1 if i==b else 0) for i in range(5)))
    return sorted(ds|{tuple(-x for x in d) for d in ds})
def load_bounds(folder):
    import gzip,json
    result={}
    for f in sorted(Path(folder).glob('*.jsonl.gz')):
        with gzip.open(f,'rt') as stream:
            for w,certs in map(json.loads,stream):result[w]={j:b for j,b,*_ in certs}
    return result
def run(rows,reg,old,db,bounds,dest,binary,depth,budget,workers,reverse=False,proofs=None,batch_size=12):
    todo=defaultdict(list);dest=Path(dest);dest.mkdir(exist_ok=True,parents=True);ds=directions();indices={d:i for i,d in enumerate(ds)}
    for w in rows:
        t,m,ks,boxes=domains(w,reg,old,db,proofs is not None,reverse);reflected=t!=signature(w)[0]
        b=tuple(bounds[w].get(indices[d[::-1] if reflected else d],min(d)*N) for d in ds)
        for coords in boxes:todo[t,*coords].append((w,m,ks,b))
    # Stable batches with similar critical-root bounds. Keep full batches during verification.
    groups=[]
    for key,rs in todo.items():
        rs.sort(key=lambda r:(r[3][indices[(1,1,0,0,0)]]//4096,r[3][indices[(0,0,0,1,1)]]//4096,r[1],r[0]))
        for off in range(0,len(rs),batch_size):groups.append((key,off,rs[off:off+batch_size]))
    def job(task):
        key,off,rs=task;t,*coords=key;name='_'.join(map(str,[*key,off]));selected=rs if proofs is None else [r for r in rs if r[0] in proofs]
        if not selected:return set()
        cuts={}
        for d,values in zip(ds,zip(*(r[3] for r in rs))):
            b=min(values)
            if b<=min(d)*N:continue
            co=tuple(d[i]-d[i+1] for i in range(4));div=math.gcd(*co)
            cf=tuple(x//div for x in co);rhs=(b-d[-1]*N)//div
            cuts[cf]=max(rhs,cuts.get(cf,-100*N))
        form=dest/(name+'.lin');form.write_text(''.join(' '.join(map(str,(*a,b)))+'\n' for a,b in sorted(cuts.items())))
        inp=dest/(name+'.in');out=dest/(name+'.out')
        inp.write_text(''.join(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n' for w,m,ks,b in selected))
        cmd=[binary,inp,str(depth),out,'independent' if proofs is not None else 'search']
        if proofs is None:cmd.append(str(budget))
        cmd+=list(map(str,coords))+[form]
        with (dest/(name+'.log')).open('w') as stream:subprocess.run(cmd,check=True,stderr=stream)
        yes=set(out.read_text().split());targets={r[0] for r in selected};assert yes<=targets
        if proofs is not None:assert yes==targets,name
        return targets-yes
    still=set()
    with ThreadPoolExecutor(workers) as pool:
        for misses in pool.map(job,sorted(groups,key=lambda g:-len(g[-1]))):still.update(misses)
    found=sorted((set(rows) if proofs is None else set(proofs))-still)
    (dest/'accepted.txt').write_text(''.join(w+'\n' for w in found));print(dest,len(rows),len(groups),len(found),flush=True);return found
if __name__=='__main__':
    from launch import inherited,ROOT
    import sys,time
    name,source,rev=sys.argv[1:];rows=Path(source).read_text().split()
    while not (ROOT/'lp/done').exists():time.sleep(2)
    reg,old,db=inherited(ROOT.parent/'input49/rolle7_stage48');bound=load_bounds(ROOT/'lp')
    got=run(rows,reg,old,db,bound,ROOT/name,ROOT/'projected49',55,2100,6,bool(int(rev)))
    run(rows,reg,old,db,bound,ROOT/(name+'_checked'),ROOT/'projected_check49',55,0,6,bool(int(rev)),set(got))
