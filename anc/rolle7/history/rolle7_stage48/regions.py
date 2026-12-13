from pathlib import Path
import subprocess,sys,gzip,json
from concurrent.futures import ThreadPoolExecutor
from family48 import R
def project(w,a,size):
    used=[0]*6;tail='';sign=0;right=7
    for c in w:
        if c=='0':right-=1;continue
        d=int(c)-1;j=used[d];used[d]+=1
        if a<=j<a+size-d:
            if right%2==0:sign|=1<<len(tail)
            tail+=str(d)
    assert len(tail)==size*(size+1)//2
    return tail,sign
def independent_projection(w,a,size):
    labels=[(int(c)-1,w[:i].count(c),w[i:].count('0')%2==0) for i,c in enumerate(w) if c!='0']
    sel=[(d,s) for d,j,s in labels if j>=a and j+d<a+size]
    return ''.join(str(d) for d,s in sel),sum(int(s)<<i for i,(d,s) in enumerate(sel))
def run_cases(cases,dest,a,size,k,audit=False,jobs=4):
    dest=Path(dest);dest.mkdir(exist_ok=True,parents=True);by={}
    for t,m in cases:by.setdefault(t,set()).add(m)
    def job(t):
        source=dest/(t+'.in');out=dest/(t+'.out')
        source.write_text(''.join(f'{t} {t}_{m} {m}\n' for m in sorted(by[t])))
        with (dest/(t+'.log')).open('w') as stream:
            subprocess.run([R/(('local_check' if audit else 'local')+str(size)),source,'34',out,'independent' if audit else 'search','0' if audit else '120000',str(a),str(k)],check=True,stderr=stream)
        if audit:assert set(out.read_text().split())=={f'{t}_{m}' for m in by[t]}
    with ThreadPoolExecutor(jobs) as pool:list(pool.map(job,sorted(by,key=lambda t:-len(by[t]))))
    return sorted((t,int(m)) for p in dest.glob('*.out') for t,m in (s.split('_') for s in p.read_text().split()))
def run(base):
    dest=R/'regional';dest.mkdir(exist_ok=True);summary=[]
    for size in (4,3,5):
      for a in range((6-size)//2+1):
        cas={project(v,a,size) for w in base for v in [w,w[::-1]]};already=set()
        for k in (2,4,8,16,32):
            left=cas-already;key=f'{size}_{a}_{k}'
            got=run_cases(left,dest/key,a,size,k)
            if got:
                ok=run_cases(got,dest/(key+'_ok'),a,size,k,True)
                assert ok==got
            already.update(got)
            summary.extend((size,a,k,t,m) for t,m in got)
            (dest/'verified.tsv.tmp').write_text(''.join(' '.join(map(str,row))+'\n' for row in summary))
            (dest/'verified.tsv.tmp').replace(dest/'verified.tsv')
            print(key,'tested',len(left),'new',len(got),flush=True)
    (dest/'done').write_text('ok\n')
if __name__=='__main__':run((R/'base.txt').read_text().splitlines())
