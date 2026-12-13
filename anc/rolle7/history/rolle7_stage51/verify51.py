"""Reconcile stage 51 against the immutable stage 50 archive and check every new exclusion."""
from base51 import P as ROOT,S50,S49,base,lines
from verify50 import tree_headers,normalized
from support50 import check as verify_lp
from prev_restore44 import signature
from controls import verify as verify_positive
from positive_checks import check_all
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import hashlib,json,csv,gzip,subprocess,argparse
from pathlib import Path
MODES={'reflect':True,'fresh':False,'fresh_reverse':True,'fiber':False,'fiber_rest':False,'fiber_reverse':True,'dist':False,'dist_reverse':True}
def tag(w,reverse):
    def decode(s):
        p=q=0;a=b=0;r=[]
        for c in reversed(s):
            if c=='0':p=1-p
            elif c=='1':q=1-q
            else:a=2*a+1-q;b=2*b+1-p;r.append(str(int(c)-2))
        return ''.join(r[::-1]),a,b
    u,v=decode(w),decode(w[::-1])
    chosen=(max if reverse else min)(u,v)
    return chosen,v==chosen and u!=v
def family(initial,excluded,positive):
    def count(ws):return Counter(signature(v)[0] for w in ws for v in (w,w[::-1]))
    prev,ex,po=map(count,(initial,excluded,positive))
    with (S50/'results/derivative_families.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
    assert len({r['tail'] for r in rows})==len(rows)==2706
    text=['tail\tcertified_oriented\tunknown_oriented\tstatus51\tstatus50'];states=Counter();active=set()
    for r in rows:
        t=r['tail'];assert int(r['unknown_oriented'])==prev[t]
        known=int(r['certified_oriented'])+po[t];unknown=prev[t]-ex[t]-po[t];assert unknown>=0
        s='extends' if known else ('unresolved' if unknown else 'does_not_extend')
        if s=='unresolved':active.add(t)
        states[s]+=1;text.append(f"{t}\t{known}\t{unknown}\t{s}\t{r['status50']}")
    inc=sum(any(signature(z)[0] in active for z in [w,w[::-1]]) for w in set(initial)-set(excluded)-set(positive))
    return '\n'.join(text)+'\n',dict(states),inc
def verify(root,workers=5):
    assert __debug__ and workers>=1
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1);assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    previous=json.loads((S50/'summary.json').read_text());m=json.loads((root/'summary.json').read_text())
    assert [previous[k] for k in ('lower','upper','gap','remaining_canonical')]==[104792,113416,8624,4312]
    allw=base();assert sorted(set(allw))==allw and len(allw)==4312
    assert all(w<w[::-1] and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1)) for w in allw)
    words=set(allw);accepted=set();jobs=[];trees=Counter();stats={}
    for mode,rev in MODES.items():
        by={tag(w,rev)[0]:w for w in words};assert len(by)==len(words)
        wanted=lines(root/'runs'/(mode+'.targets.gz'));assert wanted==sorted(set(wanted)) and set(wanted)<=words
        seen=set();fiber_count=0
        for f in sorted((root/'runs'/mode).glob('*.proof.gz')):
            raw=gzip.decompress(f.read_bytes());ids=tree_headers(raw);assert ids and all(t==f.name.split('.')[0] for t,q,p in ids)
            ws=[by[z] for z in ids];assert set(ws)<=set(wanted) and not seen.intersection(ws);seen.update(ws)
            count=sum(line.startswith(b'6 ') for line in raw.splitlines());fiber_count+=count
            assert mode.startswith('fiber') or count==0
            jobs.append((mode,f,ids,ws,rev));trees[mode]+=len(ids)
        stats[mode]=dict(targets=len(wanted),confirmed=len(seen),incremental=len(seen-accepted),extremum_leaves=fiber_count)
        assert sorted(seen)==lines(root/'runs'/(mode+'.proved.gz'));accepted.update(seen)
    assert stats==m['passes']
    rows=[json.loads(s) for s in (root/'results/positive.jsonl').read_text().splitlines()]
    pos=set()
    for row in rows:
        w=row['word'];assert w in words-accepted-pos;verify_positive(w,row['certificate']);pos.add(w)
    assert check_all(rows)==len(pos)
    rem=words-accepted-pos
    assert sorted(accepted)==lines(root/'results/excluded_canonical.txt.gz') and sorted(rem)==lines(root/'results/unresolved_canonical.txt.gz')
    lo=104792+2*len(pos);hi=113416-2*len(accepted);assert hi-lo==2*len(rem)
    assert (lo,hi,hi-lo,len(rem),len(accepted),len(pos),8624-(hi-lo))==tuple(m[k] for k in ('lower','upper','gap','remaining_canonical','canonical_exclusions','canonical_realizations','gain'))
    fam,fs,inc=family(words,accepted,pos);assert fam==(root/'results/derivative_families.tsv').read_text() and fs==m['family_status'] and inc==m['remaining_in_open_families']
    old=set(lines(S50/'runs/chart.targets.gz'));bounds={};seen=set();supports=0
    for f in [S50/'runs/chart.multipliers.jsonl.gz',*sorted((root/'newlp').glob('*.gz'))]:
        with gzip.open(f,'rt')as h:
            for w,proof in map(json.loads,h):
                assert w not in seen;seen.add(w)
                if f.parent.name=='newlp':assert w in words-old;supports+=len(proof)
                if w in accepted:bounds[w]=verify_lp(w,proof,True)
    assert seen==words|old and set(bounds)==accepted and supports==m['new_supports']
    from distances import check as distance_check,distrows
    dneeded={w for mode,f,ids,ws,rev in jobs if mode.startswith('dist') for w in ws}
    db={};dc=0;dseen=set()
    for path in sorted((root/'distance_lp').glob('*.gz')):
        with gzip.open(path,'rt')as h:
            for w,proof in map(json.loads,h):
                assert w not in dseen;dseen.add(w);dc+=len(proof)
                if w in dneeded:db[w]=distance_check(w,proof)
    assert dseen==set(lines(root/'runs/dist.targets.gz')) and dneeded==set(db) and dc==m['distance_supports']
    print('Integer duals checked for all',len(accepted),'exclusions.',flush=True)
    with TemporaryDirectory() as td:
        tmp=Path(td);binary=tmp/'recheck'
        subprocess.run(['g++','-O3','-std=c++17','-I',str(S49),str(root/'replay_fiber.cpp'),'-o',str(binary)],check=True)
        dbin=tmp/'dist_check'
        subprocess.run(['g++','-O3','-std=c++17','-I',str(S49),str(root/'replay_dist.cpp'),'-o',str(dbin)],check=True)
        def run(job):
            mode,f,ids,ws,rev=job;prefix=tmp/(mode+f.name.split('.')[0])
            src=prefix.with_suffix('.proof');cs=prefix.with_suffix('.cuts');out=prefix.with_suffix('.out')
            src.write_bytes(gzip.decompress(f.read_bytes()));rows=[]
            for z,w in zip(ids,ws):
                c=normalized(bounds[w],tag(w,rev)[1]);rows.append(' '.join(map(str,[*z,len(c)]))+'\n'+''.join(' '.join(map(str,r))+'\n' for r in c))
            cs.write_text(''.join(rows));args=[binary,src,out,cs]
            if mode.startswith('dist'):
                dp=prefix.with_suffix('.dist');rr=[]
                for z,w in zip(ids,ws):
                    d=distrows(*db[w],tag(w,rev)[1]);rr.append(' '.join(map(str,[*z,len(d)]))+'\n'+''.join(' '.join(map(str,r))+'\n' for r in d))
                dp.write_text(''.join(rr));args=[dbin,src,out,cs,dp]
            subprocess.run(args,check=True)
            assert out.read_text().splitlines()==[' '.join(map(str,z)) for z in ids]
        with ThreadPoolExecutor(workers)as pool:list(pool.map(run,jobs))
    print('Replayed trees:',dict(trees),'of which extremum leaves:',sum(v['extremum_leaves'] for v in stats.values()),flush=True)
    print(json.dumps({k:m[k] for k in ('lower','upper','gap','remaining_canonical','gain')}),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--workers',type=int,default=5);o=a.parse_args();verify(ROOT,o.workers)
