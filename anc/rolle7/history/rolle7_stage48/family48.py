from pathlib import Path
import gzip,subprocess
from concurrent.futures import ThreadPoolExecutor
from prev_restore44 import signature
R=Path(__file__).resolve().parent
def parent_inside(root):
    return set(gzip.decompress((root/'runs/inside.proved.gz').read_bytes()).decode().splitlines())
def rank(w,local):
    if not w.endswith('6543210'):return 4,25
    return (1,16) if w in local else (0,1)
def make_groups(words,local,reverse=False):
    groups={}
    for w in words:
        t,mask=(max if reverse else min)(signature(w),signature(w[::-1]))
        left=w if (t,mask)==signature(w) else w[::-1]
        a,b=rank(left,local);c,d=rank(left[::-1],local)
        key=(t,a,b,c,d)
        groups.setdefault(key,[]).append((w,left,mask))
    return groups
def run(words,local,dest,binary,depth,cap,workers,reverse=False,check=False):
    work=Path(dest);work.mkdir(exist_ok=True,parents=True)
    by=make_groups(words,local,reverse)
    def job(key):
        t,a,b,c,d=key
        name='_'.join(map(str,key));f=work/(name+'.in');out=work/(name+'.out')
        records=by[key]
        f.write_text(''.join(f'{t} {word} {m}\n' for word,left,m in records))
        cmd=[str(Path(binary).resolve()),f,str(depth),out,'independent' if check else 'search']
        if not check:cmd.append(str(cap))
        cmd+=list(map(str,[a,b,c,d]))
        with (work/(name+'.log')).open('w') as stream:subprocess.run(cmd,check=True,stderr=stream)
        if check:assert set(out.read_text().splitlines())=={row[0] for row in records}
    with ThreadPoolExecutor(workers) as pool:list(pool.map(job,sorted(by,key=lambda k:-len(by[k]))))
    rows=sorted(w for p in work.glob('*.out') for w in p.read_text().splitlines())
    assert len(set(rows))==len(rows) and set(rows)<=set(words)
    (work/'accepted.txt').write_text(''.join(w+'\n' for w in rows))
    print(dest,len(words),len(by),len(rows),flush=True)
    return rows
if __name__=='__main__':
    import sys
    src,out,binary,dep,cap,j,reverse=sys.argv[1:]
    run(Path(src).read_text().splitlines(),parent_inside(R.parent/'input48/rolle7_stage47'),out,binary,int(dep),int(cap),int(j),bool(int(reverse)))
