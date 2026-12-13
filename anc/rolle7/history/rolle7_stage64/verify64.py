"""Rebuild stage 64 from stage 63, with exact certificates and synchronous graph waves."""
from base64_stage import *
from audit64 import check_one
from concurrent.futures import ProcessPoolExecutor
from collections import Counter

from verify60 import replay_graph as inherited_graph
def replay_graph(w,p,known,full):
    if p[0]=='reverse':return replay_graph(w[::-1],p[1],known,full)
    if p[0]=='pinned':
        from mixed64 import replay
        return replay(w,p,known,full)
    if p[0] in ('anchors','turn2','finite2','finitejets'):
        from anchors64 import replay
        return replay(w,p,known,full)
    if p[0] in ('freejets','freefinite'):
        from jetfinite64 import replay
        return replay(w,p,known,full)
    if p[0]=='direction':
        from direction63 import replay
        return replay(w,p,known,full)
    if p[0]=='vertical':
        from vertical62 import replay
        return replay(w,p,known,full)
    return inherited_graph(w,p,known,full)

def packed(line):
    if isinstance(line,str):line=line.encode()
    w,m,_=json.loads(line)
    return w,m,gzip.compress(line,compresslevel=1,mtime=0)

def check_packed(record):
    w,m,data=record
    raw=json.loads(gzip.decompress(data));assert raw[:2]==[w,m]
    return check_one(raw)

def stage(individual,waves,expected=None,workers=4):
    known,base=dataset();rem=base.copy();summ=json.loads((PARENT/'summary.json').read_text())
    assert [summ[k] for k in ('lower','upper','gap')]==[104792,108686,3894]
    assert len({w for w,m,p in individual})==len(individual)
    assert all(w in rem for w,m,p in individual)
    from strong57 import verified,BOX
    checked={}
    for start in range(0,len(individual),48):
        part=individual[start:start+48];BOX.clear();verified({w for w,m,b in part})
        with ProcessPoolExecutor(workers) as pool:
            for (w,m,b),n in zip(part,pool.map(check_packed,part)):
                assert type(n)==int and n>0
                checked[w]=n
        print(f"verified {len(checked)}/{len(individual)} individual certificates",file=sys.stderr,flush=True)
    BOX.clear()
    if expected is not None:assert expected==checked
    rem-=checked.keys()
    methods=Counter(m for w,m,p in individual)
    for wave in waves:
        assert wave and wave.keys()<=rem
        full=rem|{w[::-1] for w in rem}
        for w,(p,count) in wave.items():
            n=replay_graph(w,p,known,full);assert n==count and count>0,(w,p,n,count)
            q=p[1] if p[0]=='reverse' else p
            if q[0]=='jet':group='jet'+str(len(set(abs(a) for a in q[1])))
            elif q[0]=='orbit':group='projective' if q[2]<0 else 'root'
            else:group=q[0] if q[0]!='legacy' else q[1][0]
            methods[group]+=1
        rem-=wave.keys()
    cert=Counter(signature(w)[0] for w in known)
    def counttails(ws):return Counter(signature(v)[0] for w in ws for v in (w,w[::-1]))
    prev=counttails(base);now=counttails(rem);fs=families()
    assert len(fs)==len({r['tail'] for r in fs})==2706
    assert (set(cert)|set(prev))<={r['tail'] for r in fs}
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus64\tstatus63'];totals=Counter();opened=set();closed=[]
    for r in fs:
        t=r['tail'];assert int(r['unknown_oriented'])==prev[t] and int(r['certified_oriented'])==cert[t]
        tag='extends' if cert[t] else 'unresolved' if now[t] else 'does_not_extend'
        if tag=='unresolved':opened.add(t)
        if tag!=r['status63']:assert r['status63']=='unresolved' and tag=='does_not_extend';closed.append(t)
        totals[tag]+=1;table.append('\t'.join((t,str(cert[t]),str(now[t]),tag,r['status63'])))
    open_count=sum(any(signature(v)[0] in opened for v in (w,w[::-1])) for w in rem)
    gap=len(rem)*2;gain=summ['gap']-gap
    assert gain==2*(len(individual)+sum(len(wave) for wave in waves))
    info=dict(stage=64,lower=len(known),upper=len(known)+gap,gap=gap,gain=gain,remaining_canonical=len(rem),canonical_exclusions=gain//2,canonical_realizations=0,individual=len(individual),graph=sum(map(len,waves)),methods=dict(sorted(methods.items())),wave_sizes=list(map(len,waves)),family_status=dict(totals),remaining_in_open_families=open_count,newly_closed_oriented_families=closed)
    return info,checked,base-rem,rem,'\n'.join(table)+'\n'

def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        dig,name=line.split('  ',1)
        with (ROOT/name).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==dig
    r=ROOT/'results'
    with gzip.open(r/'individual.jsonl.gz','rb') as f:individual=[packed(line) for line in f]
    waves=json.loads((r/'graphs.json').read_text())
    a,c,x,y,t=stage(individual,waves,json.loads((r/'verified_counts.json').read_text()),int(sys.argv[1]) if len(sys.argv)>1 else 4)
    assert a==json.loads((ROOT/'summary.json').read_text()) and sorted(x)==lines(r/'excluded_canonical.txt.gz') and sorted(y)==lines(r/'unresolved_canonical.txt.gz') and t==(r/'derivative_families.tsv').read_text()
    print(json.dumps(a),flush=True)
if __name__=='__main__':main()
