"""Rebuild every credited certificate from the strict word and its parent evidence."""
from base55 import *
from checkcone55 import replay as cone_replay
from collections import Counter
import subprocess,argparse
from concurrent.futures import ProcessPoolExecutor
def family(base,excluded,pos):
    count=lambda ws:Counter(signature(z)[0] for w in ws for z in (w,w[::-1]))
    B,X,Y=map(count,[base,excluded,pos]);rows=['tail\tcertified_oriented\tunknown_oriented\tstatus55\tstatus54'];tot=Counter();opened=set()
    with (S54/'results/derivative_families.tsv').open()as f:previous=list(csv.DictReader(f,delimiter='\t'))
    assert len(set(r['tail'] for r in previous))==len(previous)==2706
    for r in previous:
        t=r['tail'];assert B[t]==int(r['unknown_oriented'])
        certified=int(r['certified_oriented'])+Y[t];remain=B[t]-X[t]-Y[t];assert remain>=0
        status='extends' if certified else 'unresolved' if remain else 'does_not_extend';tot[status]+=1
        if status=='unresolved':opened.add(t)
        rows.append(f"{t}\t{certified}\t{remain}\t{status}\t{r['status54']}")
    n=sum(any(signature(t)[0] in opened for t in (w,w[::-1])) for w in set(base)-set(excluded)-set(pos))
    return '\n'.join(rows)+'\n',dict(tot),n
def needs(w,m):
    if m.startswith('ym'):
        assert m[2] in '45';return False,False
    if m.startswith('box') or m in ('cone2','implicit','mirror'):return True,False
    if not (m.startswith('m') or m.startswith('bm') or m.startswith('zm')):return False,False
    from mixed55 import layout,spec
    b,r=spec(m.removeprefix('b'));pos=set(layout(w,b,r)[1])
    return tuple(all(i in pos for i,s in enumerate(w) if int(s)==d) for d in (2,1))
def prepare(ledger,tmp):
    from verify53 import load_supports
    from dbm54 import build as dbm
    from implicit55 import build as imp
    global supports,old,bins
    U=set();Q=set();modes=set()
    for r in ledger:
        w,m=r['word'],r['mode'];modes.add(m);s,q=needs(w,m)
        if s or q:U.add(w)
        if q:Q.add(w)
    supports,old=load_supports(U,Q);bins={m:fn(tmp,True) for m,fn in [('mirror',dbm),('implicit',imp)] if m in modes}
def job(r):
    w=r['word'];m=r['mode'];file=P/'proofs'/(r['digest']+'.gz');raw=gzip.decompress(file.read_bytes())
    assert hashlib.sha256(raw).hexdigest()==r['digest'];raw=raw.decode()
    A,E,s=supports.get(w,(None,None,[]));q=old.get(w,[])
    if m in ('implicit','mirror'):
        from verify51 import tag
        from verify50 import tree_headers,normalized
        t,flip=tag(w,m=='mirror');assert tree_headers(raw.encode())==[t]
        with tempfile.TemporaryDirectory()as d:
            dd=Path(d);tree=dd/'tree';tree.write_text(raw);out=dd/'out';cuts=dd/'cuts';rows=normalized(s,flip)
            cuts.write_text(' '.join(map(str,[*t,len(rows)]))+'\n'+''.join(' '.join(map(str,row))+'\n' for row in rows))
            subprocess.run([bins[m],tree,out,cuts],check=True);assert out.read_text().split()==list(map(str,t))
        return len(raw.splitlines())-1
    if m.startswith('box'):
        from checkbox55 import replay
        extra=json.loads(gzip.decompress((P/'planes'/(w+'.json.gz')).read_bytes()))
        return replay(w,m[3:],raw,A,E,s,q,extra)
    if m.startswith('c') and m!='cone2':
        from checkcube55 import replay
        return replay(w,m,raw)
    if m.startswith('ym'):
        assert m[2] in '45' and not s and not q
        return cone_replay(w[::-1],m[1:],raw,[],[])
    return cone_replay(w,m,raw,s,q)
def verify(workers):
    assert __debug__ and workers>=1
    for l in (P/'SHA256SUMS').read_text().splitlines():
        dig,name=l.split('  ',1)
        with (P/name).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==dig,name
    m=json.loads((P/'summary.json').read_text());prev=json.loads((S54/'summary.json').read_text())
    base=set(words());assert len(base)==len(words())==3878 and all(w<w[::-1] for w in base)
    assert [prev[k] for k in ('lower','upper','gap')]==[104792,112548,7756]
    records=list(map(json.loads,lines(P/'results/certificates.jsonl.gz')));exc={r['word'] for r in records}
    assert sorted(exc)==lines(P/'results/excluded_canonical.txt.gz') and exc<=base and len(exc)==len(records)
    positive=json.loads((P/'positive.json').read_text());pos={r['word'] for r in positive['witnesses']}
    from positive_checks import check_all
    from controls import verify as check
    assert len(pos)==len(positive['witnesses'])==check_all(positive['witnesses']) and pos<=base-exc
    for r in positive['witnesses']:check(r['word'],r['certificate'])
    assert sorted(base-exc-pos)==lines(P/'results/unresolved_canonical.txt.gz')
    lo=104792+2*len(pos);hi=112548-2*len(exc);gap=hi-lo
    assert [lo,hi,gap,7756-gap,len(base-exc-pos),len(exc),len(pos)]==[m[k] for k in ('lower','upper','gap','gain','remaining_canonical','canonical_exclusions','canonical_realizations')]
    fam,stat,n=family(base,exc,pos);assert fam==(P/'results/derivative_families.tsv').read_text() and stat==m['family_status'] and n==m['remaining_in_open_families']
    assert dict(Counter(r['mode'] for r in records))==m['credited_by_mode']
    entries=[json.loads(line) for line in lines(P/'runs/whole.jsonl.gz')]
    assert len(entries)==len(base) and {e[0] for e in entries}==base and Counter(e[1] for e in entries)=={'unknown':len(base)}
    proj=list(map(json.loads,lines(P/'runs/projection.jsonl.gz')))
    members=[w for e in proj for w in e[3]]
    assert len(set(members))==len(members)==len(base) and set(members)==base
    assert Counter(e[1] for e in proj)==m['solver_results']['projection']
    full=list(map(json.loads,lines(P/'runs/focused.jsonl.gz')))
    assert len(full)==len({e[0] for e in full})==45 and all(e[0] in base for e in full)
    assert Counter(e[1] for e in full)==m['solver_results']['focused']
    assert m['positive_searches']==positive['searches']
    with tempfile.TemporaryDirectory()as d:
        prepare(records,Path(d))
        with ProcessPoolExecutor(workers)as pool:total=sum(pool.map(job,sorted(records,key=lambda r:r['mode']),chunksize=2))
    assert m['proof_nodes']==total
    print(json.dumps({k:m[k] for k in ('lower','upper','gap','gain','remaining_canonical','proof_nodes','family_status','remaining_in_open_families')}))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--workers',type=int,default=5);verify(a.parse_args().workers)
