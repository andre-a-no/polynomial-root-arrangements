"""Reconcile Stage 48 and replay all accepted exact certificates."""
import argparse, csv, gzip, hashlib, io, json, subprocess, tempfile, zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from family48 import run as basic_run
from dynamic import run as local_run,dictionary
from strip_cover import run as strip_run,strips
from controls import verify as check_positive
from prev_restore44 import signature
R=Path(__file__).resolve().parent
PASSES={'scan':('check48.cpp',52,'min'),'main':('dynamic_check48.cpp',54,'min'),
        'richer':('dynamic_check48.cpp',55,'max'),'contract':('contract_check48.cpp',52,'min'),
        'strips':('strips_check48.cpp',54,'min'),'deep':('deep_check48.cpp',58,'min')}
def unpack(raw):return gzip.decompress(raw).decode().splitlines()
def old_data(archive):
 with zipfile.ZipFile(archive) as z:
    def get(n):return z.read('rolle7_stage47/'+n)
    base=unpack(get('results/unresolved_canonical.txt.gz'))
    old=set(unpack(get('runs/inside.proved.gz')))
    return base,old,get('results/derivative_families.tsv').decode(),json.loads(get('summary.json'))
def family_status(raw,base,ex,pos):
 def incidence(words):
    c=Counter()
    for w in words:
        t=signature(w)[0];c[t]+=1;c[t[::-1]]+=1
    return c
 init,exc,new=map(incidence,(base,ex,pos))
 counts=Counter();lines=['tail\tcertified_oriented\tunknown_oriented\tstatus48\tstatus47']
 table=list(csv.DictReader(io.StringIO(raw),delimiter='\t'));assert len(table)==len({r['tail'] for r in table})==2706
 for r in table:
    t=r['tail'];assert int(r['unknown_oriented'])==init[t];known=int(r['certified_oriented'])+new[t];left=init[t]-exc[t]-new[t]
    assert left>=0;status='extends' if known else ('unresolved' if left else 'does_not_extend')
    counts[status]+=1;lines.append(f"{t}\t{known}\t{left}\t{status}\t{r['status47']}")
 return '\n'.join(lines)+'\n',dict(counts)
def compile_cpp(source,binary,size=None):
 args=['g++','-O3','-std=c++17']
 if size is not None:args+=['-DSIZELOC='+str(size)]
 subprocess.run([*args,source,'-o',binary],check=True)
def exact_regions(src,tmp,geo_rows,band_rows,workers):
 jobs=defaultdict(set)
 for line in geo_rows:
    s,a,k,t,m=line.split();jobs['local',int(s),int(a),int(k),t].add(int(m))
 for line in band_rows:
    j,t,m=line.split();jobs['band',5,0,int(j),t].add(int(m))
 binaries={}
 for mode,s in sorted({key[:2] for key in jobs}):
    bin=tmp/(mode+str(s));compile_cpp(src/('local_check48.cpp' if mode=='local' else 'bands_check48.cpp'),bin,s)
    binaries[mode,s]=bin
 def family(item):
    (mode,s,a,k,t),masks=item
    assert len(t)==s*(s+1)//2 and all(t.count(str(d))==s-d for d in range(s))
    assert all(0<=m<1<<len(t) for m in masks)
    key='_'.join(map(str,[mode,s,a,k,t]));inp=tmp/(key+'.in');out=tmp/(key+'.out')
    inp.write_text(''.join(f'{t} {m} {m}\n' for m in sorted(masks)))
    subprocess.run([binaries[mode,s],inp,'34',out,'independent','0',str(a),str(k)],check=True,stderr=subprocess.DEVNULL)
    assert sorted(map(int,out.read_text().split()))==sorted(masks),key
 with ThreadPoolExecutor(workers) as pool:list(pool.map(family,jobs.items()))
def verify(src,full,workers):
 assert __debug__ and workers>=1
 for line in (src/'SHA256SUMS').read_text().splitlines():
    h,f=line.split('  ',1);assert hashlib.sha256((src/f).read_bytes()).hexdigest()==h,f
 base,old,fam,prev=old_data(src/'stage47.zip');assert base==sorted(set(base)) and len(base)==8761
 assert (prev['lower'],prev['upper'],prev['gap'])==(104788,122310,17522)
 assert all(w<w[::-1] and [w.count(str(i)) for i in range(7)]==list(range(7,0,-1)) for w in base)
 base=set(base);meta=json.loads((src/'summary.json').read_text());ex=set();pos=set();claimed={}
 for n in PASSES:
    inputs=unpack((src/'runs'/(n+'.targets.gz')).read_bytes());d=unpack((src/'runs'/(n+'.proved.gz')).read_bytes())
    assert inputs==sorted(set(inputs)) and d==sorted(set(d)) and set(d)<=set(inputs)<=base
    assert meta['passes'][n]['targets']==len(inputs) and meta['passes'][n]['confirmed']==len(d)
    claimed[n]=d;ex.update(d)
 for row in map(json.loads,(src/'results/positive.jsonl').read_text().splitlines()):
    w=row['word'];assert w in base and w not in pos|ex;check_positive(w,row['certificate']);pos.add(w)
 assert sorted(ex)==unpack((src/'results/excluded_canonical.txt.gz').read_bytes())
 rem=sorted(base-ex-pos);assert rem==unpack((src/'results/unresolved_canonical.txt.gz').read_bytes())
 assert len(rem)==meta['remaining_canonical'] and len(pos)==meta['canonical_realizations'] and len(ex)==meta['canonical_exclusions']
 lo=104788+2*len(pos);hi=122310-2*len(ex)
 assert (lo,hi,hi-lo)==(meta['lower'],meta['upper'],meta['gap']) and hi-lo==2*len(rem) and meta['gain']==17522-hi+lo
 ft,fs=family_status(fam,base,ex,pos);assert ft==(src/'results/derivative_families.tsv').read_text() and fs==meta['family_status']
 geo_rows=(src/'results/regional.tsv').read_text().splitlines();band_rows=(src/'results/bands.tsv').read_text().splitlines()
 assert len(set(geo_rows))==len(geo_rows)==meta['regional_rules'] and len(set(band_rows))==len(band_rows)==meta['band_rules']
 reg=dictionary(geo_rows);db=strips(band_rows)
 if full:
    with tempfile.TemporaryDirectory() as work:
        tmp=Path(work)
        exact_regions(src,tmp,geo_rows,band_rows,workers);print('regional exclusions checked',len(geo_rows),len(band_rows),flush=True)
        for n,(code,depth,orient) in PASSES.items():
            ds=claimed[n];binary=tmp/(code+'.bin')
            if not binary.exists():compile_cpp(src/code,binary)
            out=tmp/n
            if n=='scan':answer=basic_run(ds,old,out,binary,depth,0,workers,False,True)
            elif n in ('strips','deep'):answer=strip_run(ds,reg,old,db,out,binary,depth,0,workers,True)
            else:answer=local_run(ds,reg,old,out,binary,depth,0,workers,orient,True)
            assert ds==answer,n
 print(json.dumps({k:meta[k] for k in ['lower','upper','gap','remaining_canonical','canonical_exclusions','canonical_realizations']}),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--ledger-only',action='store_true');p.add_argument('--workers',type=int,default=4);v=p.parse_args()
 verify(R,not v.ledger_only,v.workers)
