"""Recompute the evidence against the parent archive, including all mandatory chart boxes."""
from base53 import *
from check52 import initial,harmonic,verify_shape,dual_rows,span
from verify49 import supported
from verify_lp49 import dirs,certified,D as PROJECTION
from support50 import check as verify_old
from verify50 import normalized,tree_headers
from verify51 import tag
from shape_bounds50 import vectors
from cover49 import domains
from check52 import inherit
from controls import verify as check_positive
from positive_checks import check_all
from collections import Counter
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
from build53 import emit
from wide53 import emit_wide
import argparse,subprocess,math,lzma,numpy as np
MODES=['fiber','sec','allmarkers','project','wide4','cross','fine_a']
def qcheck(w,A,E,proof):
    r=[k for k,c in enumerate(w) if c=='1']
    basis=np.asarray([span(a,b) for a,b in zip(r,r[1:])]);total=span(r[0],r[-1])
    dual_rows(A,E,proof,[(1,np.array(d)@basis,total) for d in dirs()],PROJECTION,True)
    result=[min(d)*65536 for d in dirs()]
    for idx,val,*_ in proof:result[idx]=val
    return result
def shape_rows(bound,rev):
    result=set()
    for d,rhs in zip(vectors(),bound):
        if rhs<=min(d)*65536:continue
        row=[rhs,0,0,0,-rhs]
        for j,c in enumerate(d[::-1] if rev else d):row[j]-=c*65536;row[j+1]+=c*65536
        g=math.gcd(*row);result.add(tuple(c//g for c in row))
    return sorted(result)
def full_rows(w,rev,A,E):
    out=[]
    for gap in [*A,*E,*(-E)]:
        g=list(map(int,gap))
        if rev:g.reverse()
        c=[u-v for u,v in zip([0,*g],[*g,0])]
        assert sum(c)==0 and sum(map(abs,c))*100000<2**62
        pairs=[(i,k) for i,k in enumerate(c) if k]
        out.append(' '.join(map(str,[len(pairs),*(n for p in pairs for n in p)])))
    return (w[::-1] if rev else w)+' '+str(len(out))+'\n'+'\n'.join(out)+'\n'
def family(base,excluded,pos):
    count=lambda ws:Counter(signature(z)[0] for w in ws for z in [w,w[::-1]])
    B,X,Y=map(count,[base,excluded,pos]);rows=['tail\tcertified_oriented\tunknown_oriented\tstatus53\tstatus52'];tot=Counter();opened=set()
    with (S52/'results/derivative_families.tsv').open()as f:previous=list(csv.DictReader(f,delimiter='\t'))
    assert len(set(r['tail'] for r in previous))==len(previous)==2706
    for r in previous:
        t=r['tail'];assert B[t]==int(r['unknown_oriented'])
        certified=int(r['certified_oriented'])+Y[t];remain=B[t]-X[t]-Y[t];assert remain>=0
        status='extends' if certified else 'unresolved' if remain else 'does_not_extend'
        tot[status]+=1
        if status=='unresolved':opened.add(t)
        rows.append(f"{t}\t{certified}\t{remain}\t{status}\t{r['status52']}")
    n=sum(any(signature(t)[0] in opened for t in (w,w[::-1])) for w in set(base)-set(excluded)-set(pos))
    return '\n'.join(rows)+'\n',dict(tot),n
def load_supports(ws,q_old):
    reg={};ha={};old={}
    for mode,dest in [('regional',reg),('harm',ha)]:
        for f in (S52/mode).glob('*.gz'):
            with gzip.open(f,'rb')as h:
                for line in h:
                    w=line[2:30].decode()
                    if w in ws:dest[w]=json.loads(line)[1:]
    if q_old:
        seen=set()
        with lzma.open(S49/'runs/support_all.jsonl.xz','rb')as f:
            for line in f:
                w=line[2:30].decode()
                if w in q_old:
                    v,p=json.loads(line);assert v==w and w not in seen;seen.add(w);old[w]=certified(w,p)
        assert seen==q_old
        with gzip.open(S50/'runs/mixed.multipliers.jsonl.gz','rb')as f:
            for line in f:
                w=line[2:30].decode()
                if w in q_old:
                    v,p=json.loads(line);assert w==v;old[w]=list(map(max,old[w],verify_old(w,p,False)))
    data={}
    for w in sorted(ws):
        A,E=initial(w);regb=verify_shape(w,A,E,reg[w][0]);A=harmonic(w,A,E,ha[w][0])
        hb=verify_shape(w,A,E,ha[w][1]);data[w]=(A,E,list(map(max,hb,regb)))
    return data,old
def four(w,mode,rev,record,support,qold,bins,tmp):
    A,E,s=support;t,m,ks,boxes=domains(w,*inherit(),True,rev);flip=(t,m)!=signature(w)
    assert boxes
    if mode=='project':q=qcheck(w,A,E,record['qproof'])
    else:q=qold[w]
    factor=16 if mode=='wide4' else 1
    cs=tmp/(w+'.lin');cuts=supported(q,flip);cs.write_text(''.join(' '.join(map(str,[*r,v*factor]))+'\n' for r,v in sorted(cuts.items())))
    Path(str(cs)+'.s').write_text(''.join(' '.join(map(str,r))+'\n' for r in shape_rows(s,flip)))
    if mode in ('fiber','sec','allmarkers'):Path(str(cs)+'.x').write_text(full_rows(w,flip,A,E))
    f=tmp/(w+'.in');f.write_text(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n')
    depth=58 if mode in ('fiber','sec','allmarkers') else 63 if mode=='wide4' else 60
    total=0
    for b in boxes:
        o=tmp/(w+'.ok');u=subprocess.run([bins['fiber' if mode=='fiber' else 'sec' if mode=='sec' else 'all' if mode=='allmarkers' else 'wide' if mode=='wide4' else 'cross'],f,str(depth),o,'independent',*map(str,[x*factor for x in b]),cs],capture_output=True,check=True)
        assert o.read_text().split()==[w],(w,mode,u.stderr)
        total+=1
    return total
def verify(workers):
    assert __debug__ and workers>=1
    for row in (P/'SHA256SUMS').read_text().splitlines():
        h,f=row.split('  ',1)
        with (P/f).open('rb') as stream:assert hashlib.file_digest(stream,'sha256').hexdigest()==h,f
    previous=json.loads((S52/'summary.json').read_text());m=json.loads((P/'summary.json').read_text())
    assert [previous[k] for k in ('lower','upper','gap','remaining_canonical')]==[104792,112750,7958,3979]
    base=set(words());assert len(base)==3979 and sorted(base)==words() and all(w<w[::-1] for w in base)
    ds={};found={};allw=set()
    for mode in MODES:
        tested=lines(P/'runs'/(mode+'.targets.gz'));done=lines(P/'runs'/(mode+'.found.gz'))
        assert tested==sorted(set(tested)) and done==sorted(set(done)) and set(done)<=set(tested)<=base
        found[mode]=set(done);ds[mode]=set(done)-allw;allw.update(done)
        assert m['passes'][mode]==[len(tested),len(done),len(ds[mode])]
    assert sorted(allw)==lines(P/'results/excluded_canonical.txt.gz')
    records=list(map(json.loads,lines(P/'results/certificates.jsonl.gz')))
    assert len(records)==len(allw) and {r['word'] for r in records}==allw
    for r in records:assert r['word'] in ds[r['mode']]
    ledger=list(map(json.loads,lines(P/'runs/replays.jsonl.gz')))
    allrecs={(r['mode'],r['word']):r for r in ledger}
    assert len(ledger)==len(allrecs) and set(allrecs)=={(k,w) for k,v in found.items() for w in v}
    assert all(allrecs[r['mode'],r['word']]==r for r in records)
    posrows=json.loads((P/'positive.json').read_text())['witnesses'];pos={r['word'] for r in posrows}
    assert len(pos)==len(posrows) and pos<=base-allw and check_all(posrows)==len(pos)
    for r in posrows:check_positive(r['word'],r['certificate'])
    rem=sorted(base-allw-pos);assert rem==lines(P/'results/unresolved_canonical.txt.gz')
    lower=104792+2*len(pos);upper=112750-2*len(allw);gap=upper-lower
    assert (lower,upper,gap,len(rem),7958-gap)==tuple(m[k] for k in ('lower','upper','gap','remaining_canonical','gain'))
    assert gap==2*len(rem) and m['canonical_exclusions']==len(allw) and m['canonical_realizations']==len(pos)
    fam,status,n=family(base,allw,pos);assert fam==(P/'results/derivative_families.tsv').read_text() and status==m['family_status'] and n==m['remaining_in_open_families']
    support,old=load_supports(allw,found['cross']|found['allmarkers']|found['sec']|found['fiber']|found['wide4'])
    inherit();print('Reconstructed both systems of interval bounds for',len(allw),'words.',flush=True)
    with TemporaryDirectory()as d:
        tmp=Path(d);bins={'cross':tmp/'cross','fine':tmp/'fine'}
        subprocess.run(['g++','-O3','-std=c++17',S52/'replay_cross.cpp','-o',bins['cross']],check=True)
        subprocess.run(['g++','-O3','-std=c++17','-I',S49,S52/'fine/replay_grid.cpp','-lgmpxx','-lgmp','-o',bins['fine']],check=True)
        if found['allmarkers']:bins['all']=emit(tmp,True)
        if found['sec']:bins['sec']=emit(tmp,True,True)
        if found['wide4']:bins['wide']=emit_wide(tmp,True)
        if found['fiber']:bins['fiber']=emit(tmp,True,False,True)
        tagmap={tag(w,False)[0]:w for w in base};assert len(tagmap)==len(base)
        proved=set();jobs=[];nodes=0
        for f in (P/'runs/fine_a').glob('*.proof.gz'):
            raw=gzip.decompress(f.read_bytes());ids=tree_headers(raw);assert ids and all(z[0]==f.name.split('.')[0] for z in ids)
            ws={tagmap[z] for z in ids};assert not ws&proved;proved|=ws
            nodes+=len(raw.splitlines())-len(ids);jobs.append((f,raw,ids))
        assert nodes==m['proof_nodes'] and proved==found['fine_a']
        def grid(job):
            file,raw,ids=job;f=tmp/(file.name+'.tree');f.write_bytes(raw);cs=f.with_suffix('.cuts');rows=[]
            for z in ids:
                w=tagmap[z];_,flip=tag(w,False);cuts=normalized(support[w][2],flip)
                rows.append(' '.join(map(str,[*z,len(cuts)])))
                rows.extend(' '.join(map(str,[*r[:3],r[3]*64])) for r in cuts)
            cs.write_text('\n'.join(rows)+'\n');o=f.with_suffix('.ok')
            subprocess.run([bins['fine'],f,o,cs],check=True)
            assert o.read_text().splitlines()==[' '.join(map(str,z)) for z in ids]
        for mode in MODES:(tmp/('proof_'+mode)).mkdir(exist_ok=True)
        def job(key):
            mode,w=key;r=allrecs[key];assert type(r['reverse'])==bool
            return four(w,mode,r['reverse'],r,support[w],old,bins,tmp/('proof_'+mode))
        with ThreadPoolExecutor(workers)as pool:
            list(pool.map(grid,jobs));count=sum(pool.map(job,sorted(k for k in allrecs if k[0]!='fine_a')))
        print('Replayed',nodes,'tree nodes and',count,'four-dimensional domains.',flush=True)
    print(json.dumps({k:m[k] for k in ('lower','upper','gap','remaining_canonical','gain')}),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=4);verify(p.parse_args().workers)
