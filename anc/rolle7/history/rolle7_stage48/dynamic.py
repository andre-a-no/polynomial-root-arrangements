from pathlib import Path
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from family48 import R,parent_inside
from regions import project,independent_projection
from prev_restore44 import signature
CLUSTERS=[(a,s) for s in (3,4,5) for a in range(7-s)]
def dictionary(lines):
    out={}
    for line in lines:
        s,a,k,t,m=line.split();key=(int(s),int(a),t,int(m));out[key]=min(int(k),out.get(key,1000))
    return out
def rules(word,reg,check=False):
    proj=independent_projection if check else project
    def get(w,a,s):
        if a>(6-s)//2:return 0
        t,m=proj(w,a,s)
        return reg.get((s,a,t,m),0)
    out=[]
    for a,s in CLUSTERS:
        k=[v for v in (get(word,a,s),get(word[::-1],6-s-a,s)) if v]
        out.append(min(k,default=0))
    return out
def cutoff(w,k,old):
    from fractions import Fraction
    opts=[Fraction(0),Fraction(4,25) if not w.endswith('6543210') else Fraction(0),
          Fraction(1,16) if w in old else Fraction(0),Fraction(1,k) if k else Fraction(0)]
    return max(opts)
def run(rows,reg,old,dest,bin,depth,budget,workers,orientation='min',check=False):
    dest=Path(dest);dest.mkdir(exist_ok=True,parents=True);groups=defaultdict(list)
    for w in rows:
        t,m=(min if orientation=='min' else max)(signature(w),signature(w[::-1]))
        left=w if (t,m)==signature(w) else w[::-1]
        ks=rules(left,reg,check)
        l=cutoff(left,ks[-2],old);r=cutoff(left[::-1],ks[-1],old)
        groups[t,l.numerator,l.denominator,r.numerator,r.denominator].append((w,m,ks))
    def job(key):
        t,a,b,c,d=key;name='_'.join(map(str,key));f=dest/(name+'.in');out=dest/(name+'.out')
        records=groups[key];f.write_text(''.join(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n' for w,m,ks in records))
        cmd=[str(Path(bin).resolve()),f,str(depth),out,'independent' if check else 'search']
        if not check:cmd.append(str(budget))
        cmd+=list(map(str,[a,b,c,d]))
        with (dest/(name+'.log')).open('w') as stream:subprocess.run(cmd,check=True,stderr=stream)
        if check:assert set(out.read_text().split())=={r[0] for r in records}
    with ThreadPoolExecutor(workers) as pool:list(pool.map(job,sorted(groups,key=lambda k:-len(groups[k]))))
    out=sorted(w for p in dest.glob('*.out') for w in p.read_text().split())
    assert len(set(out))==len(out) and set(out)<=set(rows)
    (dest/'accepted.txt').write_text(''.join(w+'\n' for w in out))
    print(dest,len(rows),len(groups),len(out),flush=True);return out
if __name__=='__main__':
    import sys
    src,reg,dest,bin,dep,cap,j,o=sys.argv[1:]
    run(Path(src).read_text().splitlines(),dictionary(Path(reg).read_text().splitlines()),parent_inside(R.parent/'input48/rolle7_stage47'),dest,bin,int(dep),int(cap),int(j),o)
