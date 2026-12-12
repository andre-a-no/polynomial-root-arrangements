"""Reproduce the exact exclusions and strict realizations starting at Stage 45."""
import argparse, csv, gzip, hashlib, io, json, subprocess, tempfile, zipfile
from collections import Counter
from pathlib import Path
from dispatch import execute
from controls import verify as verify_word
from prev_restore44 import signature
R=Path(__file__).resolve().parent
def unpack(p):
    return gzip.decompress(p).decode().splitlines()
def incidence(words):
    c=Counter()
    for w in words:
        t=''.join(str(int(x)-1) for x in w if x!='0')
        c[t]+=1;c[t[::-1]]+=1
    return c
def family_table(raw,baseline,excluded,positive):
    table=list(csv.DictReader(io.StringIO(raw),delimiter='\t'))
    assert len({x['tail'] for x in table})==len(table)==2706
    unknown,no,yes=map(incidence,(baseline,excluded,positive))
    counts=Counter();lines=['tail\tcertified_oriented\tunknown_oriented\tstatus46\tstatus45']
    for row in table:
        t=row['tail'];assert int(row['unknown_oriented'])==unknown[t]
        open_words=unknown[t]-no[t]-yes[t];known=int(row['certified_oriented'])+yes[t]
        assert open_words>=0
        status='extends' if known else ('unresolved' if open_words else 'does_not_extend')
        counts[status]+=1
        lines.append(f"{t}\t{known}\t{open_words}\t{status}\t{row['status45']}")
    return '\n'.join(lines)+'\n',dict(counts)
def nf41(w):
    return any(t=='010213042135024130210' and not (m>>11)&1 and not (m>>4)&1
               for t,m in [signature(w),signature(w[::-1])])
def main():
    if not __debug__:raise SystemExit('Run without -O')
    ap=argparse.ArgumentParser();ap.add_argument('--ledger-only',action='store_true');ap.add_argument('--workers',type=int,default=4);v=ap.parse_args()
    for line in (R/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1);assert hashlib.sha256((R/f).read_bytes()).hexdigest()==h,f
    summary=json.loads((R/'summary.json').read_text())
    previous=R/'stage45.zip'
    with zipfile.ZipFile(previous) as z:
        def entry(n):return z.read('rolle7_stage45/'+n)
        base=unpack(entry('results/unresolved_canonical.txt.gz'))
        prev=json.loads(entry('summary.json'))
        oldfam=entry('results/derivative_families.tsv').decode()
        known={json.loads(w)['word'] for f in ['inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz'] for w in unpack(entry(f))}
    assert len(base)==len(set(base))==16111 and len(known)==52385 and not known.intersection(base)
    assert (prev['lower'],prev['upper'],prev['gap'])==(104770,136992,32222)
    base=set(base)
    assert all(w<w[::-1] and [w.count(str(i)) for i in range(7)]==list(range(7,0,-1)) for w in base)
    claimed={}
    for s in unpack((R/'results/excluded_by_depth.tsv.gz').read_bytes()):
        word,depth=s.split();assert word not in claimed and word in base;claimed[word]=int(depth)
    ex=set(claimed);yes=set()
    for line in (R/'results/positive.jsonl').read_text().splitlines():
        row=json.loads(line);w=row['word'];assert w in base and w not in ex|yes|known
        verify_word(w,row['certificate']);yes.add(w)
    rem=sorted(base-ex-yes)
    assert rem==unpack((R/'results/unresolved_canonical.txt.gz').read_bytes())
    ls=summary['passes'];union=set()
    for item in ls:
        rows=unpack((R/'runs'/(item['name']+'.excluded.gz')).read_bytes())
        targets=unpack((R/'runs'/(item['name']+'.targets.gz')).read_bytes())
        assert len(rows)==len(set(rows))==item['confirmed'] and len(targets)==len(set(targets))==item['examined']
        assert set(rows)<=set(targets)<=base and all(claimed[w]<=item['depth'] for w in rows)
        union.update(rows)
    assert union==ex and set(rem).isdisjoint(known)
    assert len(ex)==summary['canonical_exclusions'] and len(yes)==summary['canonical_realizations']
    assert len(rem)==summary['remaining_canonical'] and 2*len(rem)==summary['gap']
    assert 136992-2*len(ex)==summary['upper'] and 104770+2*len(yes)==summary['lower']
    assert summary['gap']==summary['upper']-summary['lower']
    ft,fs=family_table(oldfam,base,ex,yes)
    assert ft==(R/'results/derivative_families.tsv').read_text() and summary['family_status']==fs
    assert sum(map(nf41,rem))==summary['nf41_remaining']
    if not v.ledger_only:
        with tempfile.TemporaryDirectory() as td:
            d=Path(td);bin=d/'replay46'
            subprocess.run(['g++','-O3','-std=c++17',R/'replay46.cpp','-o',bin],check=True)
            for dep in sorted(set(claimed.values())):
                source=d/f'words{dep}';words=sorted(w for w,n in claimed.items() if n==dep)
                source.write_text(''.join(i+'\n' for i in words));out=d/f'out{dep}'
                execute(source,out,bin,dep,0,v.workers,mode='independent')
                assert (out/'union.txt').read_text()==source.read_text()
    print(json.dumps({k:summary[k] for k in ['lower','upper','gap','canonical_exclusions','canonical_realizations','remaining_canonical']}))
if __name__=='__main__':main()
