from base56 import *
from checkcone55 import run_tree
from model56 import layout,parse,build,constraints
from trace56 import system,constraints_trace
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
def family(exc,pos):
    base=set(words())
    count=lambda ws:Counter(signature(z)[0] for w in ws for z in (w,w[::-1]))
    B,X,Y=map(count,[base,exc,pos]);rows=['tail\tcertified_oriented\tunknown_oriented\tstatus56\tstatus55'];tot=Counter();opened=set()
    with (S55/'results/derivative_families.tsv').open()as f:previous=list(csv.DictReader(f,delimiter='\t'))
    assert len(set(r['tail'] for r in previous))==len(previous)==2706
    for r in previous:
        t=r['tail'];assert B[t]==int(r['unknown_oriented'])
        certified=int(r['certified_oriented'])+Y[t];remain=B[t]-X[t]-Y[t];assert remain>=0
        status='extends' if certified else 'unresolved' if remain else 'does_not_extend';tot[status]+=1
        if status=='unresolved':opened.add(t)
        rows.append(f"{t}\t{certified}\t{remain}\t{status}\t{r['status55']}")
    n=sum(any(signature(t)[0] in opened for t in (w,w[::-1])) for w in base-exc-pos)
    return '\n'.join(rows)+'\n',dict(tot),n
def prepare_h(words):
    global H_SUPPORT
    from verify53 import load_supports
    if words:H_SUPPORT={w:v[2] for w,v in load_supports(words,set())[0].items()}
def replay(arg):
    w,m,raw=arg
    if m.startswith('ra'):return replay((w[::-1],m[1:],raw))
    if m.startswith('j'):
        from joint56 import verify_joint
        deg,proof=json.loads(raw);return verify_joint(w,m[1:].split('+'),deg,H_SUPPORT[w],proof)
    if m.startswith('d'):
        from cancel56 import system_c,active
        md=m[1:];tr=md.startswith('t');g,pos=layout(w,*parse(md.removeprefix('t')));n,ps,*_=system_c(g,tr);ok=active(w,g,pos,tr)
        def getrow(k):
            assert k in ok;degree,v=ps[abs(k)-1];return degree,v if k>0 else tuple(-a for a in v)
        return run_tree(w,m,n,getrow,raw)
    if m.startswith('q'):
        from squared56 import verify2
        deg,proof=json.loads(raw);return verify2(w,m[1:],deg,proof)
    if m.startswith('f'):
        from focus56 import verify_focus
        deg,tree=json.loads(raw);return verify_focus(w,m[1:],deg,tree,H_SUPPORT[w])
    if m.startswith('h'):
        from shape56 import verify_shape
        deg,proof=json.loads(raw);return verify_shape(w,m[1:],deg,H_SUPPORT[w],proof)
    if m.startswith('k'):
        from couple56 import replay_coupled
        deg,tree=json.loads(raw);return replay_coupled(w,m[1:],deg,tree)
    if m.startswith('l'):
        from moment56 import check
        D,original,proof=json.loads(raw)
        if original:
            from support50 import full_rows
            original=full_rows(w)
        else:original=None
        return check(w,m[1:],D,proof,original)
    cross=m.startswith('x');alg=m.startswith('a');trace=m.startswith('t');b,sel=parse(m[1:] if cross or trace or alg else m);g,pos=layout(w,b,sel)
    extra={}
    if trace:n,reg,*_=system(g);allowed=constraints_trace(w,g,pos)
    else:n,reg,*_=build(g);allowed=constraints(w,g,pos)
    if cross:
        from cross56 import signs,inequality
        from model56 import Registry
        hdr,raw=raw.split('\n',1);sg,order=signs(w,g,pos)
        for key,(low,high) in json.loads(hdr).items():
            assert 0<=low<len(sg) and 0<=high<len(sg) and sg[low]<0<sg[high]
            d,p=inequality(g,low,high,order);local=Registry(n);idx=local.add(p,d);assert idx==1
            extra[int(key)]=local.data[0]
    if alg:
        from algebraic56 import system_a,context,difference
        from model56 import Registry
        hdr,raw=raw.split('\n',1);plain,sg=context(w,g,pos);reg_a=system_a(g)[1]
        for key,tag in json.loads(hdr).items():
            if tag[0]=='s':
                j=tag[1];assert j in plain;d,v=reg_a.data[abs(j)-1];extra[int(key)]=d,v if j>0 else tuple(-x for x in v)
            else:
                kind,lo,hi=tag;assert kind=='a' and 0<=lo<len(sg) and 0<=hi<len(sg) and sg[lo]<0<sg[hi]
                local=Registry(n);index=local.add(difference(g,lo,hi),6);assert index==1
                extra[int(key)]=local.data[0]
    def get(idx):
        if idx in extra:return extra[idx]
        assert idx in allowed,(w,m,idx);d,v=reg.data[abs(idx)-1]
        return d,v if idx>0 else tuple(-i for i in v)
    return run_tree(w,m,n,get,raw)
def verify(nworkers):
    assert __debug__ and nworkers>=1
    for l in (P/'SHA256SUMS').read_text().splitlines():
        dig,name=l.split('  ',1)
        with (P/name).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==dig,name
    m=json.loads((P/'summary.json').read_text());prev=json.loads((S55/'summary.json').read_text());base=set(words())
    assert [prev[k] for k in ('lower','upper','gap')]==[104792,111630,6838] and len(base)==len(words())==3419 and all(w<w[::-1] for w in base)
    ledger=list(map(json.loads,lines(P/'results/certificates.jsonl.gz')));exc={r['word'] for r in ledger}
    assert sorted(exc)==lines(P/'results/excluded_canonical.txt.gz') and exc<=base and len(ledger)==len(exc)
    stats=json.loads((P/'positive.json').read_text());positive=stats['witnesses'];pos={r['word'] for r in positive}
    from positive_checks import check_all
    from controls import verify as check
    assert len(pos)==len(positive)==check_all(positive) and pos<=base-exc
    for r in positive:check(r['word'],r['certificate'])
    fam,status,n=family(exc,pos);assert fam==(P/'results/derivative_families.tsv').read_text() and status==m['family_status'] and n==m['remaining_in_open_families']
    assert sorted(base-pos-exc)==lines(P/'results/unresolved_canonical.txt.gz');lo=104792+2*len(pos);hi=111630-2*len(exc)
    assert [lo,hi,hi-lo,len(base-pos-exc),6838-hi+lo,len(exc),len(pos)]==[m[k] for k in ('lower','upper','gap','remaining_canonical','gain','canonical_exclusions','canonical_realizations')]
    args=[]
    for r in sorted(ledger,key=lambda v:(v['mode'],v['word'])):
        raw=gzip.decompress((P/'proofs'/(r['digest']+'.gz')).read_bytes());assert hashlib.sha256(raw).hexdigest()==r['digest']
        args.append((r['word'],r['mode'],raw.decode()))
    prepare_h({w for w,m,r in args if m.startswith(('h','f','j'))})
    with ProcessPoolExecutor(nworkers)as pool:total=sum(pool.map(replay,args,chunksize=4))
    modes=Counter(r['mode'] for r in ledger);groups=Counter()
    for mode,c in modes.items():
        k='linear' if mode[0] in 'lhkfqj' else 'trace' if mode.startswith('t') else 'cross' if mode.startswith('x') else 'remainder' if mode.startswith(('a','ra')) else 'cancellation' if mode.startswith('d') else 'interpolation'
        groups[k]+=c
    assert dict(modes)==m['credited_by_mode'] and dict(groups)==m['credited_by_method'] and sum(m['units_by_method'].values())==total
    assert m['proof_nodes']==total
    print(json.dumps({k:m[k] for k in ('lower','upper','gap','gain','remaining_canonical','proof_nodes','family_status','remaining_in_open_families')}))
if __name__=='__main__':verify(int(sys.argv[1]) if len(sys.argv)>1 else 4)
