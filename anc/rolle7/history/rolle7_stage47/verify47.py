"""Reconcile Stage 47 with Stage 46, verify exact witnesses, and replay coverings."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile
from collections import Counter

from controls import verify as check_word
from prev_restore44 import signature

ROOT=Path(__file__).resolve().parent
PASS_INFO={
    'mir':('mirror_check.cpp',54), 'fresh':('replay46.cpp',51), 'bounded':('barrier_check.cpp',52),
    'joint':('dual_check.cpp',55), 'projected':('project_check.cpp',52),
    'inside':('independent_cluster.cpp',32), 'outside':('outer_check.cpp',54),
}

def canon(word):
    return min(word,word[::-1])

def rows(raw):
    return gzip.decompress(raw).decode().splitlines()

def plan(name,word):
    if name in ('inside','outside'):
        assert word.endswith('6543210')
        tail,mask=signature(word)
        if name=='inside':return tail[:15],mask&32767
        return tail,mask
    assert word<word[::-1]
    sel=max if name=='mir' else min
    return sel(signature(word),signature(word[::-1]))

def replay(name,words,workers,src,tmp):
    if not words:return
    binary=tmp/name
    subprocess.run(['g++','-O3','-std=c++17',src/PASS_INFO[name][0],'-o',binary],check=True)
    by={}
    for w in words:
        t,m=plan(name,w);by.setdefault(t,[]).append((w,m))
    def family(items):
        t,records=items
        inp=tmp/(name+t+'.in');out=tmp/(name+t+'.out')
        inp.write_text(''.join(f'{t} {w} {m}\n' for w,m in records))
        cmd=[binary,inp,str(PASS_INFO[name][1]),out]
        cmd+=['audit','0'] if name=='inside' else ['independent']
        subprocess.run(cmd,check=True,stderr=subprocess.DEVNULL)
        assert sorted(out.read_text().splitlines())==sorted(w for w,_ in records),t
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(family,by.items()))

def compare_families(raw,base,excluded,positive):
    def counts(words):
        c=Counter()
        for w in words:
            t=signature(w)[0];c[t]+=1;c[t[::-1]]+=1
        return c
    opened,neg,pos=map(counts,(base,excluded,positive))
    counts_by_status=Counter()
    out=['tail\tcertified_oriented\tunknown_oriented\tstatus47\tstatus46']
    changes=[]
    previous=list(csv.DictReader(io.StringIO(raw),delimiter='\t'))
    assert len(previous)==len(set(r['tail'] for r in previous))==2706
    for row in previous:
        t=row['tail'];assert int(row['unknown_oriented'])==opened[t]
        known=int(row['certified_oriented'])+pos[t];unknown=opened[t]-neg[t]-pos[t]
        assert known>=0 and unknown>=0
        status='extends' if known else ('unresolved' if unknown else 'does_not_extend')
        if status!=row['status46']:changes.append((t,row['status46'],status))
        counts_by_status[status]+=1
        out.append(f"{t}\t{known}\t{unknown}\t{status}\t{row['status46']}")
    return '\n'.join(out)+'\n',dict(counts_by_status),changes

def run(root,ledger_only,workers):
    assert __debug__ and workers>0
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1);assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    summary=json.loads((root/'summary.json').read_text())
    with zipfile.ZipFile(root/'stage46.zip') as archive:
        def entry(n):return archive.read('rolle7_stage46/'+n)
        baseline=rows(entry('results/unresolved_canonical.txt.gz'))
        prev=json.loads(entry('summary.json'))
        fam=entry('results/derivative_families.tsv').decode()
        with zipfile.ZipFile(io.BytesIO(entry('stage45.zip'))) as older:
            known={json.loads(w)['word'] for f in ['inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz'] for w in rows(older.read('rolle7_stage45/'+f))}
        known.update(json.loads(w)['word'] for w in entry('results/positive.jsonl').splitlines())
    assert len(known)==52392 and (prev['lower'],prev['upper'],prev['gap'])==(104784,132694,27910)
    base=set(baseline)
    assert sorted(base)==baseline and len(base)==13955 and base.isdisjoint(known)
    assert all(w<w[::-1] and [w.count(str(i)) for i in range(7)]==list(range(7,0,-1)) for w in base)
    pos=set()
    for line in (root/'results/positive.jsonl').read_text().splitlines():
        item=json.loads(line);w=item['word'];assert w in base-pos;check_word(w,item['certificate']);pos.add(w)
    verified={};targets={};union=set()
    for name in PASS_INFO:
        meta=summary['passes'][name];assert meta['depth']==PASS_INFO[name][1]
        a=rows((root/'runs'/(name+'.targets.gz')).read_bytes())
        v=rows((root/'runs'/(name+'.proved.gz')).read_bytes())
        assert a==sorted(set(a)) and v==sorted(set(v)) and set(v)<=set(a)
        assert len(a)==meta['examined'] and len(v)==meta['confirmed']
        assert all(canon(w) in base for w in a)
        if name not in ('inside','outside'):assert all(w==canon(w) for w in a)
        else:assert all(w.endswith('6543210') for w in a)
        verified[name]=set(v);targets[name]=set(a)
        if name!='inside':union.update(map(canon,v))
    assert targets['outside']<=verified['inside']
    assert targets['inside']=={v for w in base for v in (w,w[::-1]) if v.endswith('6543210')}
    assert sorted(union)==rows((root/'results/excluded_canonical.txt.gz').read_bytes()) and union.isdisjoint(pos)
    rem=sorted(base-union-pos)
    assert rem==rows((root/'results/unresolved_canonical.txt.gz').read_bytes())
    lower=prev['lower']+2*len(pos);upper=prev['upper']-2*len(union)
    assert (lower,upper,upper-lower)==(summary['lower'],summary['upper'],summary['gap'])
    assert len(union)==summary['canonical_exclusions'] and len(pos)==summary['canonical_realizations']
    assert len(rem)==summary['remaining_canonical'] and 2*len(rem)==upper-lower
    assert summary['gain']==prev['gap']-summary['gap']
    table,fs,changes=compare_families(fam,base,union,pos)
    assert table==(root/'results/derivative_families.tsv').read_text()
    assert fs==summary['family_status'] and len(changes)==summary['changed_family_statuses']
    if not ledger_only:
        with tempfile.TemporaryDirectory() as temp:
            for name in PASS_INFO:
                replay(name,sorted(verified[name]),workers,root,Path(temp))
                print('replayed',name,len(verified[name]),flush=True)
    print(json.dumps({k:summary[k] for k in ['lower','upper','gap','canonical_exclusions','canonical_realizations','remaining_canonical']}))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--ledger-only',action='store_true');p.add_argument('--workers',type=int,default=4)
    args=p.parse_args();run(ROOT,args.ledger_only,args.workers)
