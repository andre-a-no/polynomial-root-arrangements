"""Reproduce the phase-74 bounds and exact partition of the phase-73 remainder."""
import argparse,csv,gzip,json,multiprocessing
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from base74 import ROOT,PARENT,positives,lines,signature,digest
from quick74 import replay,identities,coefficient_audit
from verify71 import individual
from verify72 import graph
from strong57 import BOX,verified
R=ROOT/'results'
def both(ws):return set(ws)|{w[::-1] for w in ws}
def read(p):return json.loads(p.read_text())

def control(known,templates):
    import numpy as np
    from cells73 import signature as sign
    enc=lambda s:sum(1<<j if v>0 else 1<<(j+8) if v<0 else 0 for j,v in enumerate(s))
    ts=sorted({tuple(enc(s) for s in ss) for method,ss,proof in templates})
    known=sorted(known)
    for begin in range(0,len(known),1536):
        group=known[begin:begin+1536];d=np.frombuffer(''.join(group).encode(),dtype=np.uint8).reshape(-1,28)-48
        p=np.zeros(d.shape,dtype=np.uint16);n=np.zeros_like(p)
        for k in range(8):
            match=d==k
            right=np.cumsum(match[:,::-1],axis=1)[:,::-1]-match
            p|=((~match)&(right%2==0)).astype(np.uint16)<<k
            n|=((~match)&(right%2!=0)).astype(np.uint16)<<k
        code=p|(n<<8)
        assert [enc(sign(group[0],i)) for i in range(28)]==code[0].tolist()
        for seq in ts:
            reachable=code==seq[0]
            for key in seq[1:]:
                pre=np.logical_or.accumulate(reachable,axis=1)
                reachable=(code==key);reachable[:,1:]&=pre[:,:-1];reachable[:,0]=False
            assert not np.any(reachable),seq
    return len(ts)

def compute(workers):
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    known=positives();prev=read(PARENT/'summary.json');base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==prev['lower']==104792 and len(base)==prev['remaining_canonical']==902
    assert len(known)+2*len(base)==prev['upper']==106596 and prev['gap']==1804
    assert known==both(known) and all(w<w[::-1] for w in base) and not known&both(base)
    geometric=read(R/'geometric.json');cases=geometric['cases']
    assert cases.keys()<=base
    methods,steps=replay(geometric)
    nt=control(known,geometric['templates'])
    rem=base-cases.keys();trees={}
    with gzip.open(R/'individual.jsonl.gz','rb') as f:
        for line in f:
            w,m,pr=json.loads(line);assert w in rem and w not in trees
            trees[w]=gzip.compress(line,mtime=0)
    BOX.clear();verified(set(trees))
    with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context('fork')) as pool:counts=dict(pool.map(individual,trees.values()))
    assert counts.keys()==trees.keys()
    rem-=trees.keys();waves=[]
    for wave in read(R/'graphs.json'):
        assert wave and wave.keys()<=rem
        full=both(rem)
        for w,(prog,n) in wave.items():assert n>0 and graph(w,prog,known,full)==n
        waves.append(len(wave));rem-=wave.keys()
    ex=sorted(base-rem);assert len(ex)==len(cases)+len(trees)+sum(waves)
    freq=lambda ws:Counter(signature(v)[0] for v in ws)
    positive,old,new=freq(known),freq(both(base)),freq(both(rem))
    with (PARENT/'results/derivative_families.tsv').open() as f:families=list(csv.DictReader(f,delimiter='\t'))
    tails={v['tail'] for v in families}
    assert len(tails)==len(families)==2706 and set(positive)|set(old)<=tails
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus74\tstatus73']
    statuses=Counter();opened=set();closed=[]
    for entry in families:
        tail=entry['tail'];prior=entry['status73']
        assert old[tail]==int(entry['unknown_oriented']) and positive[tail]==int(entry['certified_oriented'])
        status='extends' if positive[tail] else ('unresolved' if new[tail] else 'does_not_extend')
        if prior!=status:
            assert prior=='unresolved' and status=='does_not_extend';closed.append(tail)
        if status=='unresolved':opened.add(tail)
        statuses[status]+=1;table.append('\t'.join(map(str,(tail,positive[tail],new[tail],status,prior))))
    open_pairs=sum(any(signature(v)[0] in opened for v in (w,w[::-1])) for w in rem)
    s=dict(stage=74,lower=len(known),upper=len(known)+2*len(rem),gap=2*len(rem),gain=2*len(ex),
           remaining_canonical=len(rem),canonical_exclusions=len(ex),canonical_realizations=0,
           geometric=len(cases),geometric_methods=dict(methods),geometric_checks=steps,
           sign_patterns=nt,realized_controls=len(known),identity_controls=identities(methods),coefficient_checks=coefficient_audit(geometric['templates']),
           individual=len(trees),individual_steps=sum(counts.values()),graph=sum(waves),wave_sizes=waves,
           remaining_in_open_families=open_pairs,family_status=dict(statuses),newly_closed_oriented_families=closed)
    return s,counts,ex,sorted(rem),'\n'.join(table)+'\n'
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--workers',type=int,default=2);args=parser.parse_args()
    if args.workers<1:parser.error('workers must be positive')
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1);assert digest(ROOT/name)==h,name
    s,c,x,r,f=compute(args.workers)
    assert s==read(ROOT/'summary.json') and c==read(R/'individual_counts.json')
    assert x==lines(R/'excluded_canonical.txt.gz') and r==lines(R/'unresolved_canonical.txt.gz')
    assert f==(R/'derivative_families.tsv').read_text()
    print(json.dumps(s,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
