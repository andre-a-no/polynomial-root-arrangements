"""Reconcile stage 50 and replay certified exclusions from the embedded stage 49 data."""
from base50 import P,OLD
from prev_restore44 import signature
from verify49 import parent_data,supported
from verify_lp49 import certified as inherited_support
from cover49 import domains
from controls import verify as check_positive
from support50 import check as verify_bounds,chart_directions
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from pathlib import Path
import math,csv,gzip,hashlib,lzma,json,subprocess,argparse
TREE=('primitive','direct','complement','hidden','chart')
FOUR={'mirror':(56,True),'families':(59,True),'mixed':(57,False)}
PASSES=(*FOUR,*TREE)
def lines(path):
    with gzip.open(path,'rt')as f:return f.read().splitlines()
def key(w):
    # Reconstruct the derivative labels and both signs by scanning from right to left.
    def decode(s):
        p=q=0;pbits=qbits=0;labels=[]
        for c in reversed(s):
            if c=='0':p^=1
            elif c=='1':q^=1
            else:
                pbits=pbits*2+1-p;qbits=qbits*2+1-q;labels.append(str(int(c)-2))
        return ''.join(reversed(labels)),qbits,pbits
    a,b=decode(w),decode(w[::-1])
    return (*min(a,b),b<a)
def family_table(base,excluded,positive):
    def incid(words):return Counter(signature(v)[0] for w in words for v in (w,w[::-1]))
    prev,ex,pos=map(incid,(base,excluded,positive));counts=Counter()
    out=['tail\tcertified_oriented\tunknown_oriented\tstatus50\tstatus49']
    with (OLD/'results/derivative_families.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    assert len({r['tail'] for r in rows})==len(rows)==2706
    for row in rows:
        t=row['tail'];assert int(row['unknown_oriented'])==prev[t]
        known=int(row['certified_oriented'])+pos[t];unknown=prev[t]-ex[t]-pos[t];assert unknown>=0
        s='extends' if known else ('unresolved' if unknown else 'does_not_extend')
        out.append(f"{t}\t{known}\t{unknown}\t{s}\t{row['status49']}");counts[s]+=1
    return '\n'.join(out)+'\n',dict(counts)
def normalized(rows,reverse):
    table={}
    for d,v in zip(chart_directions(),rows):
        if v<=min(d)*65536:continue
        d=list(reversed(d)) if reverse else d
        coef=[d[i]-d[i+1] for i in range(3)];g=math.gcd(*coef)
        k=tuple(c//g for c in coef);table[k]=max(table.get(k,-10**15),(v-65536*d[3])//g)
    return [(*k,v) for k,v in sorted(table.items())]
def tree_headers(buf):
    raw=buf.splitlines();i=0;ids=[]
    while i<len(raw):
        t,q,p,n=raw[i].split();n=int(n);assert n>0 and i+n<len(raw);ids.append((t.decode(),int(q),int(p)));i+=n+1
    assert i==len(raw) and len(ids)==len(set(ids));return ids
def verify(root,full,workers):
    assert __debug__ and workers>=1
    for row in (root/'SHA256SUMS').read_text().splitlines():
        h,f=row.split('  ',1);assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    meta=json.loads((root/'summary.json').read_text());prev=json.loads((OLD/'summary.json').read_text())
    assert (prev['lower'],prev['upper'],prev['gap'],prev['remaining_canonical'])==(104792,114614,9822,4911)
    original=lines(OLD/'results/unresolved_canonical.txt.gz');base=set(original);assert sorted(base)==original and len(base)==4911
    assert all(w<w[::-1] and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1)) for w in base)
    by_key={key(w)[:3]:w for w in base};assert len(by_key)==len(base)
    ex=set();claims={};targets={};pos=set()
    for name in PASSES:
        start=lines(root/'runs'/(name+'.targets.gz'));ds=lines(root/'runs'/(name+'.proved.gz'))
        assert start==sorted(set(start)) and ds==sorted(set(ds)) and set(ds)<=set(start)<=base
        targets[name]=set(start);claims[name]=set(ds);s=meta['passes'][name]
        assert [len(start),len(ds),len(set(ds)-ex)]==[s['targets'],s['confirmed'],s['incremental']];ex.update(ds)
    for row in map(json.loads,(root/'results/positive.jsonl').read_text().splitlines()):
        w=row['word'];assert w in base and w not in ex|pos;check_positive(w,row['certificate']);pos.add(w)
    rem=sorted(base-ex-pos);lo=104792+2*len(pos);hi=114614-2*len(ex)
    assert sorted(ex)==lines(root/'results/excluded_canonical.txt.gz') and rem==lines(root/'results/unresolved_canonical.txt.gz')
    assert [lo,hi,hi-lo,len(rem),9822-hi+lo,len(ex),len(pos)]==[meta[k] for k in ('lower','upper','gap','remaining_canonical','gain','canonical_exclusions','canonical_realizations')]
    assert hi-lo==2*len(rem)
    ft,fs=family_table(base,ex,pos);assert ft==(root/'results/derivative_families.tsv').read_text() and fs==meta['family_status']
    tree_jobs={}
    for name in TREE:
        found=set();jobs=[]
        for proof in sorted((root/'runs'/name).glob('*.proof.gz')):
            ids=tree_headers(gzip.decompress(proof.read_bytes()))
            assert all(t==proof.name.split('.')[0] for t,q,p in ids)
            words={by_key[s] for s in ids};assert not (words&found);found.update(words);jobs.append((proof,ids))
        assert found==claims[name],name;tree_jobs[name]=jobs
    if full:
        inherit=parent_data(OLD/'stage48.zip')[-1];previous_bounds={};needed=claims['mirror']|claims['families']
        with lzma.open(OLD/'runs/support_all.jsonl.xz','rt') as f:
            for w,proof in map(json.loads,f):
                if w in needed:previous_bounds[w]=inherited_support(w,proof)
        assert set(previous_bounds)==needed
        bound_tables={}
        for name in ('mixed','chart'):
            bounds={};seen=set();n=0
            with gzip.open(root/'runs'/(name+'.multipliers.jsonl.gz'),'rt') as f:
                for w,proof in map(json.loads,f):
                    assert w in targets[name] and w not in seen;seen.add(w);n+=len(proof)
                    if w in claims[name]:bounds[w]=verify_bounds(w,proof,name=='chart')
            assert seen==targets[name] and n==meta['supports'][name] and set(bounds)==claims[name];bound_tables[name]=bounds
        with TemporaryDirectory() as d:
            tmp=Path(d);bins={}
            def binary(cpp):
                if cpp not in bins:
                    src=root/cpp if (root/cpp).exists() else OLD/cpp
                    dest=tmp/cpp.replace('.cpp','.bin')
                    subprocess.run(['g++','-O3','-std=c++17','-I',str(OLD),src,'-o',dest],check=True);bins[cpp]=dest
                return bins[cpp]
            for name,(depth,rev) in FOUR.items():
                groups=json.loads(gzip.decompress((root/'runs'/(name+'.groups.json.gz')).read_bytes()))
                left={};code={};restr={};B=bound_tables['mixed'] if name=='mixed' else previous_bounds
                for w in claims[name]:
                    t,m,ks,boxes=domains(w,*inherit,True,rev);left[w]=set(map(tuple,boxes));code[w]=(t,m,ks)
                    restr[w]=supported(B[w],t!=signature(w)[0])
                for rect,cuts,words in groups:
                    assert len(rect)==4 and all(0<=n<=65536 for n in rect) and len(words)==len(set(words))>0
                    for w in words:
                        assert w in left and tuple(rect) in left[w];left[w].remove(tuple(rect))
                        assert all(len(r)==5 and tuple(r[:4]) in restr[w] and r[4]<=restr[w][tuple(r[:4])] for r in cuts)
                assert not any(left.values())
                b=binary('mixed_check50.cpp' if name=='mixed' else 'average_check49.cpp')
                def job(args):
                    j,(r,cuts,words)=args;f=tmp/(name+str(j)+'.in');out=f.with_suffix('.out');lf=f.with_suffix('.lin')
                    f.write_text(''.join(f'{code[w][0]} {w} {code[w][1]} '+' '.join(map(str,code[w][2]))+'\n' for w in words))
                    lf.write_text(''.join(' '.join(map(str,row))+'\n' for row in cuts))
                    subprocess.run([b,f,str(depth),out,'independent',*map(str,r),lf],check=True,stderr=subprocess.DEVNULL)
                    assert sorted(words)==sorted(out.read_text().split())
                with ThreadPoolExecutor(workers)as pool:list(pool.map(job,enumerate(groups)))
                print(name,len(claims[name]),'replayed',flush=True)
            for name in TREE:
                b=binary('replay_'+('primitive' if name=='primitive' else ('direct' if name in ('direct','complement') else name))+'.cpp')
                def tree_job(item):
                    source,ids=item;t=source.name.split('.')[0];f=tmp/(name+t+'.proof');out=f.with_suffix('.checked')
                    f.write_bytes(gzip.decompress(source.read_bytes()));args=[b,f,out]
                    if name=='chart':
                        cf=f.with_suffix('.cuts');rows=[]
                        for tag in ids:
                            w=by_key[tag];cuts=normalized(bound_tables['chart'][w],key(w)[3])
                            rows.append(' '.join(map(str,[*tag,len(cuts)]))+'\n'+''.join(' '.join(map(str,r))+'\n' for r in cuts))
                        cf.write_text(''.join(rows));args.append(cf)
                    subprocess.run(args,check=True)
                    assert out.read_text().splitlines()==[' '.join(map(str,k)) for k in ids]
                with ThreadPoolExecutor(workers)as pool:list(pool.map(tree_job,tree_jobs[name]))
                print(name,len(claims[name]),'replayed',flush=True)
    print(json.dumps({k:meta[k] for k in ('lower','upper','gap','remaining_canonical','canonical_exclusions','canonical_realizations')}),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--ledger-only',action='store_true');a.add_argument('--workers',type=int,default=5);o=a.parse_args();verify(P,not o.ledger_only,o.workers)
