"""Cross-check a reproducibly selected sample of stage 45 against its archived claims."""
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import zipfile

BASE=Path(__file__).resolve().parent
archive=Path(sys.argv[1]).resolve()
COUNT=16
def pick_key(word):
    return hashlib.sha256(('rolle45-crosscheck-v1 '+word).encode()).digest()
def sig(w):
    symbols=[i for i in range(len(w)) if w[i]!='0']
    tail=''.join(str(int(w[i])-1) for i in symbols)
    mask=sum(1<<j for j,i in enumerate(symbols) if w[i+1:].count('0')%2==0)
    return tail,mask
def tail(w):
    return min(sig(w)[0],sig(w[::-1])[0])
with zipfile.ZipFile(archive) as z:
    prefix='rolle7_stage45/'
    def read_rows(name):
        return gzip.decompress(z.read(prefix+name)).decode().splitlines()
    source=z.read(prefix+'replay.cpp').decode()
    base=set(read_rows('inputs/stage44.txt.gz'))
    unexplored=base.copy()
    selected={}
    for depth in (24,32,40,46):
        w=read_rows(f'results/excluded_depth{depth}.txt.gz')
        assert len(w)==len(set(w)) and set(w)<=unexplored
        unexplored-=set(w)
        selected[depth]=sorted(w,key=pick_key)[:COUNT]
    positive={json.loads(w)['word'] for w in read_rows('results/new_witnesses.jsonl.gz')}
    known={json.loads(w)['word'] for w in read_rows('inputs/witnesses.jsonl.gz')}|positive
    assert len(known)==52385 and len(positive)==24 and positive<=unexplored
    unexplored-=positive
    assert unexplored==set(read_rows('results/unresolved_canonical.txt.gz'))
bytail={}
for w in sorted(known,key=pick_key):
    bytail.setdefault(tail(w),[]).append(w)
# Keep the independent checker for marker bounds. Replace integration, normalization
# and choice of orientation. UBSan checks that signed arithmetic does not overflow.
source=source.replace('scale=65536','scale=98303')
old='std::min(decode(w),decode(reverse))'
assert source.count(old)==1
source=source.replace(old,'std::max(decode(w),decode(reverse))')
start=source.index('            Exact lowSum=0,highSum=0;')
end=source.index('            Integral v=negative%2',start)
source=source[:start]+'''            // Directly integrate the product in the monomial basis on [0,1].
            auto primitive=[&](const int *first,const int *last){
                std::array<Exact,7> c{}; c[0]=1;
                for(int k=0;k<6;k++){
                    std::array<Exact,7> next{};
                    for(int j=0;j<=k;j++){
                        next[j]+=first[k]*c[j];
                        next[j+1]+=(last[k]-first[k])*c[j];
                    }
                    c=next;
                }
                Exact result=0;
                for(int j=0;j<=6;j++)result+=(420/(j+1))*c[j];
                check(result>=0,"integral of nonnegative product");
                return result;
            };
            Exact a0=primitive(al,bl)*std::max(0,low[b]-high[a]);
            Exact a1=primitive(ar,br)*(high[b]-low[a]);
            check(a0<=a1,"reversed integral bounds");
'''+source[end:]
(BASE/'cross.cpp').write_text(source)
subprocess.run(['g++','-std=c++17','-O2','-fsanitize=undefined','-fno-sanitize-recover=all',str(BASE/'cross.cpp'),'-o',str(BASE/'cross')],check=True)
controls=set(); plan=[]
for depth,words in selected.items():
    for w in words:
        candidates=bytail.get(tail(w),[])
        matched=next((v for v in candidates if v not in controls),None)
        if matched:controls.add(matched)
        plan.append((depth,w,False))
print('Selected',sum(map(len,selected.values())),'excluded and',len(controls),'known realized controls in the sampled families.',flush=True)
plan.extend((46,w,True) for w in sorted(controls))
def test(item):
    index,(d,w,truth)=item
    t,m=max(sig(w),sig(w[::-1]))
    p=BASE/f'{index}.in';out=BASE/f'{index}.out'
    p.write_text(f'{t} {w} {m}\n')
    proc=subprocess.run([BASE/'cross',p,str(d+6),out,'independent'],check=True,capture_output=True,text=True)
    words=out.read_text().splitlines()
    assert words in ([],[w])
    excluded=bool(words)
    assert not (truth and excluded),(w,'known witness excluded')
    nodes=int(proc.stderr.split()[-1])
    return dict(word=w,original_depth=d,test_depth=d+6,known_realized=truth,excluded=excluded,nodes=nodes)
with concurrent.futures.ThreadPoolExecutor(6) as pool:
    records=list(pool.map(test,enumerate(plan)))
report={'stage':45,'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'grid':98303,'sample_selection':'16 lowest SHA256 values of UTF-8 "rolle45-crosscheck-v1 "+word per depth','records':records}
(BASE/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
for depth in selected:
    rows=[r for r in records if r['original_depth']==depth and not r['known_realized']]
    print(depth,sum(r['excluded'] for r in rows),len(rows))
print('Negative control false exclusions',sum(r['excluded'] for r in records if r['known_realized']),'/',len(controls),'nodes',sum(r['nodes'] for r in records),flush=True)
