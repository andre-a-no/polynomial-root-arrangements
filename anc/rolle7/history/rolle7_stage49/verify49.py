"""Reconcile and replay stage 49 from the embedded stage-48 checkpoint."""
from pathlib import Path
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import hashlib,io,csv,gzip,json,math,zipfile,subprocess,argparse,lzma
from cover49 import domains,signature
from dynamic import dictionary
from cover49 import strips
from controls import verify as check_positive
from verify_lp49 import certified,dirs,N
R=Path(__file__).resolve().parent
PASSES={'reverse':('deep_check48.cpp',56,True),'projected':('projected_check49.cpp',55,False),
        'average':('average_check49.cpp',55,True),'families':('average_check49.cpp',56,False)}
PARENT_SHA='f6c7bd933729782140f46fb4460eaa3b9504f5c5f87cc77967908d9aaea59a44'
def lines(file):return gzip.decompress(file.read_bytes()).decode().splitlines()
def parent_data(file):
    assert hashlib.sha256(file.read_bytes()).hexdigest()==PARENT_SHA
    with zipfile.ZipFile(file) as z:
        def read(p):return z.read('rolle7_stage48/'+p)
        prev=json.loads(read('summary.json'))
        assert (prev['lower'],prev['upper'],prev['gap'],prev['remaining_canonical'])==(104792,115400,10608,5304)
        base=gzip.decompress(read('results/unresolved_canonical.txt.gz')).decode().splitlines()
        fam=read('results/derivative_families.tsv').decode()
        reg=dictionary(read('results/regional.tsv').decode().splitlines());db=strips(read('results/bands.tsv').decode().splitlines())
        with zipfile.ZipFile(io.BytesIO(read('stage47.zip'))) as older:
            old=set(gzip.decompress(older.read('rolle7_stage47/runs/inside.proved.gz')).decode().split())
    assert len(base)==len(set(base))==5304 and base==sorted(base) and all(w<w[::-1] and [w.count(str(i)) for i in range(7)]==list(range(7,0,-1)) for w in base)
    return set(base),fam,(reg,old,db)
def family_table(raw,base,ex,pos):
    def incid(ws):
        return Counter(signature(v)[0] for w in ws for v in (w,w[::-1]))
    init,exc,new=map(incid,(base,ex,pos));counts=Counter()
    out=['tail\tcertified_oriented\tunknown_oriented\tstatus49\tstatus48']
    src=list(csv.DictReader(io.StringIO(raw),delimiter='\t'));assert len(src)==len({r['tail'] for r in src})==2706
    for r in src:
        t=r['tail'];assert init[t]==int(r['unknown_oriented'])
        known=int(r['certified_oriented'])+new[t];left=init[t]-exc[t]-new[t];assert left>=0
        status='extends' if known else ('unresolved' if left else 'does_not_extend')
        counts[status]+=1;out.append(f"{t}\t{known}\t{left}\t{status}\t{r['status48']}")
    return '\n'.join(out)+'\n',dict(counts)
def supported(bounds,flipped):
    dct={}
    for d,b in zip(dirs(),bounds):
        if flipped:d=d[::-1]
        a=tuple(j-k for j,k in zip(d,d[1:]));g=math.gcd(*a);key=tuple(j//g for j in a)
        dct[key]=max(dct.get(key,-10**10),(b-d[-1]*N)//g)
    return dct

def verify(src,full,workers):
    assert __debug__ and workers>0
    for row in (src/'SHA256SUMS').read_text().splitlines():
        h,f=row.split('  ',1);assert hashlib.sha256((src/f).read_bytes()).hexdigest()==h,f
    base,fam,inherit=parent_data(src/'stage48.zip')
    meta=json.loads((src/'summary.json').read_text());claims={};ex=set();pos=set();all_lp=set()
    for name in PASSES:
        start=lines(src/'runs'/(name+'.targets.gz'));accepted=lines(src/'runs'/(name+'.proved.gz'))
        assert start==sorted(set(start)) and accepted==sorted(set(accepted)) and set(accepted)<=set(start)<=base
        stats=meta['passes'][name];assert (len(start),len(accepted),len(set(accepted)-ex))==(stats['targets'],stats['confirmed'],stats['incremental'])
        claims[name]=set(accepted);ex.update(accepted)
        if name!='reverse':all_lp.update(accepted)
    for row in map(json.loads,(src/'results/positive.jsonl').read_text().splitlines()):
        w=row['word'];assert w in base and w not in ex|pos;check_positive(w,row['certificate']);pos.add(w)
    rem=sorted(base-ex-pos)
    assert sorted(ex)==lines(src/'results/excluded_canonical.txt.gz') and rem==lines(src/'results/unresolved_canonical.txt.gz')
    lo=104792+2*len(pos);hi=115400-2*len(ex)
    assert (len(rem),len(pos),len(ex),lo,hi,hi-lo,10608-hi+lo)==tuple(meta[k] for k in ('remaining_canonical','canonical_realizations','canonical_exclusions','lower','upper','gap','gain'))
    assert hi-lo==2*len(rem)
    report,status=family_table(fam,base,ex,pos)
    assert report==(src/'results/derivative_families.tsv').read_text() and status==meta['family_status']
    hints={}
    with gzip.open(src/'results/support_bounds.jsonl.gz','rt') as stream:
        for w,entries in map(json.loads,stream):
            assert w in base and w not in hints and all(0<=j<len(dirs()) and type(b) is int for j,b in entries)
            hints[w]=entries
    assert set(hints)==base and sum(map(len,hints.values()))==meta['generated_supports']
    if full:
        bounds={};ncert=0
        with lzma.open(src/'runs/support_all.jsonl.xz','rt') as f:
            for w,cuts in map(json.loads,f):
                assert hints.pop(w)==[r[:2] for r in cuts]
                if w not in all_lp:continue
                assert w not in bounds
                bounds[w]=certified(w,cuts);ncert+=len(cuts)
        assert not hints and set(bounds)==all_lp
        print('Certified supports',ncert,'on',len(bounds),'words',flush=True)
        with TemporaryDirectory() as work:
            tmp=Path(work);bins={}
            for name,(cpp,depth,rev) in PASSES.items():
                binary=tmp/cpp.replace('.cpp','.bin')
                if cpp not in bins:
                    subprocess.run(['g++','-O3','-std=c++17',src/cpp,'-o',binary],check=True);bins[cpp]=binary
                groups=json.loads(gzip.decompress((src/'runs'/(name+'.groups.json.gz')).read_bytes()))
                expected=defaultdict(set);supported_by={};code={}
                for w in claims[name]:
                    t,m,ks,boxes=domains(w,*inherit,True,rev);code[w]=(t,m,ks)
                    expected[w]=set(map(tuple,boxes));assert len(boxes)==len(expected[w])
                    if name!='reverse':supported_by[w]=supported(bounds[w],t!=signature(w)[0])
                for i,(rect,cuts,words) in enumerate(groups):
                    assert len(rect)==4 and all(0<=v<=N for v in rect) and len(words)==len(set(words))>0
                    for w in words:
                        assert w in claims[name] and tuple(rect) in expected[w];expected[w].remove(tuple(rect))
                        if name=='reverse':assert not cuts
                        else:
                            for *direction,value in cuts:
                                assert len(direction)==4 and tuple(direction) in supported_by[w] and value<=supported_by[w][tuple(direction)],(w,direction,value)
                assert all(not pending for pending in expected.values())
                def replay(task):
                    i,(rect,cuts,words)=task;prefix=tmp/(name+str(i));source=prefix.with_suffix('.in');out=prefix.with_suffix('.out')
                    source.write_text(''.join(f'{code[w][0]} {w} {code[w][1]} '+' '.join(map(str,code[w][2]))+'\n' for w in words))
                    cmd=[binary,source,str(depth),out,'independent',*map(str,rect)]
                    if name!='reverse':
                        lin=prefix.with_suffix('.lin');lin.write_text(''.join(' '.join(map(str,row))+'\n' for row in cuts));cmd.append(lin)
                    subprocess.run(cmd,check=True,stderr=subprocess.DEVNULL)
                    assert sorted(words)==sorted(out.read_text().split()),(name,i)
                with ThreadPoolExecutor(workers) as pool:list(pool.map(replay,enumerate(groups)))
                print(name,len(groups),'groups,',len(claims[name]),'words verified',flush=True)
    print(json.dumps({k:meta[k] for k in ('lower','upper','gap','remaining_canonical','canonical_exclusions','canonical_realizations')}),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--ledger-only',action='store_true');ap.add_argument('--workers',type=int,default=5);o=ap.parse_args();verify(R,not o.ledger_only,o.workers)
