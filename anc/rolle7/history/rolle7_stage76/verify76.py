"""Reproduce the phase-76 bounds and exact partition of the phase-75 remainder."""
import argparse,csv,gzip,json,multiprocessing
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from base76 import ROOT,PARENT,positives,lines,signature,digest
from compact76 import compute as verify_ratios
from verify71 import individual
from verify72 import graph
from strong57 import BOX,verified
R=ROOT/'results'
def both(ws):return set(ws)|{w[::-1] for w in ws}
def read(p):return json.loads(p.read_text())

def compute(workers):
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    known=positives();prev=read(PARENT/'summary.json');base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==prev['lower']==104792 and len(base)==prev['remaining_canonical']==858
    assert len(known)+2*len(base)==prev['upper']==106508 and prev['gap']==1716
    assert known==both(known) and all(w<w[::-1] for w in base) and not known&both(base)
    with gzip.open(R/'ratios.json.gz','rt') as f:ratios=json.load(f)
    assert ratios.keys()<=base
    rem=base-ratios.keys();trees={}
    with gzip.open(R/'individual.jsonl.gz','rb') as f:
        for line in f:
            w,m,pr=json.loads(line);assert w in rem and w not in trees
            trees[w]=gzip.compress(line,mtime=0)
    with gzip.open(R/'coupled.json.gz','rt') as f:coupled=json.load(f)
    assert coupled.keys()<=rem and not coupled.keys()&trees.keys()
    BOX.clear();verified(set(trees)|coupled.keys())
    info=verify_ratios(ratios)
    types=Counter('+'.join(f'{name}x{n}' for name,n in m) for m,p in ratios.values())
    with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context('fork')) as pool:counts=dict(pool.map(individual,trees.values()))
    assert counts.keys()==trees.keys()
    ccounts={}
    if coupled:
        from coupled76 import replay
        for w,record in coupled.items():ccounts[w]=replay(w,record)
    rem-=coupled.keys()
    rem-=trees.keys();waves=[]
    for wave in read(R/'graphs.json'):
        assert wave and wave.keys()<=rem
        full=both(rem)
        for w,(prog,n) in wave.items():assert n>0 and graph(w,prog,known,full)==n
        waves.append(len(wave));rem-=wave.keys()
    ex=sorted(base-rem);assert len(ex)==len(ratios)+len(trees)+len(coupled)+sum(waves)
    freq=lambda ws:Counter(signature(v)[0] for v in ws)
    positive,old,new=freq(known),freq(both(base)),freq(both(rem))
    with (PARENT/'results/derivative_families.tsv').open() as f:families=list(csv.DictReader(f,delimiter='\t'))
    tails={v['tail'] for v in families}
    assert len(tails)==len(families)==2706 and set(positive)|set(old)<=tails
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus76\tstatus75']
    statuses=Counter();opened=set();closed=[]
    for entry in families:
        tail=entry['tail'];prior=entry['status75']
        assert old[tail]==int(entry['unknown_oriented']) and positive[tail]==int(entry['certified_oriented'])
        status='extends' if positive[tail] else ('unresolved' if new[tail] else 'does_not_extend')
        if prior!=status:
            assert prior=='unresolved' and status=='does_not_extend';closed.append(tail)
        if status=='unresolved':opened.add(tail)
        statuses[status]+=1;table.append('\t'.join(map(str,(tail,positive[tail],new[tail],status,prior))))
    open_pairs=sum(any(signature(v)[0] in opened for v in (w,w[::-1])) for w in rem)
    s=dict(stage=76,lower=len(known),upper=len(known)+2*len(rem),gap=2*len(rem),gain=2*len(ex),
           remaining_canonical=len(rem),canonical_exclusions=len(ex),canonical_realizations=0,
           ratio_pairs=len(ratios),ratio_methods=dict(types),ratio_cells=info['cells'],ratio_nodes=info['nodes'],
           positive_controls=info['control_words'],control_runs=info['control_runs'],coupled=len(coupled),coupled_steps=sum(ccounts.values()),
           individual=len(trees),individual_steps=sum(counts.values()),graph=sum(waves),wave_sizes=waves,
           remaining_in_open_families=open_pairs,family_status=dict(statuses),newly_closed_oriented_families=closed)
    return s,dict(counts,**ccounts),ex,sorted(rem),'\n'.join(table)+'\n'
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
