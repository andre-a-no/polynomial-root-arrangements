"""Reproduce the exact partition of the stage-76 remainder and the bounds of stage 77."""
import argparse
import csv
import gzip
import json
from collections import Counter
from base77 import ROOT,PARENT,digest,lines,positives,signature
from compact77 import compute as ratio_counts
from verify71 import individual
from verify72 import graph
from strong57 import BOX,verified

R=ROOT/'results'
def both(words):
    return set(words)|{w[::-1] for w in words}
def read(p):
    return json.loads(p.read_text())
def compute():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    prev=read(PARENT/'summary.json');known=positives()
    base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    assert len(known)==prev['lower']==104792 and known==both(known)
    assert len(base)==prev['remaining_canonical']==833 and all(w<w[::-1] for w in base)
    assert not both(base)&known and len(known)+2*len(base)==prev['upper']==106458
    with gzip.open(R/'ratios.json.gz','rt') as f:ratios=json.load(f)
    assert set(ratios)<=base
    stats=ratio_counts(ratios);rem=base-ratios.keys()
    with gzip.open(R/'individual.jsonl.gz','rb') as f:trees={json.loads(line)[0]:line for line in f}
    assert set(trees)<=rem
    BOX.clear();verified(set(trees))
    counts=dict(individual(gzip.compress(line,mtime=0)) for line in trees.values())
    assert counts.keys()==trees.keys()
    rem-=trees.keys();waves=[]
    for wave in read(R/'graphs.json'):
        assert wave and set(wave)<=rem
        full=both(rem)
        for w,(p,count) in wave.items():assert count>0 and graph(w,p,known,full)==count
        waves.append(len(wave));rem-=wave.keys()
    ex=sorted(base-rem)
    freq=lambda words:Counter(signature(v)[0] for v in words)
    positive,old,new=freq(known),freq(both(base)),freq(both(rem))
    with (PARENT/'results/derivative_families.tsv').open() as f:family=list(csv.DictReader(f,delimiter='\t'))
    tails={v['tail'] for v in family}
    assert len(tails)==len(family)==2706 and set(positive)|set(old)<=tails
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus77\tstatus76']
    statuses=Counter();opened=set();closed=[]
    for entry in family:
        tail=entry['tail'];prior=entry['status76']
        assert old[tail]==int(entry['unknown_oriented']) and positive[tail]==int(entry['certified_oriented'])
        status='extends' if positive[tail] else ('unresolved' if new[tail] else 'does_not_extend')
        if prior!=status:
            assert prior=='unresolved' and status=='does_not_extend';closed.append(tail)
        if status=='unresolved':opened.add(tail)
        statuses[status]+=1;table.append('\t'.join(map(str,(tail,positive[tail],new[tail],status,prior))))
    open_pairs=sum(any(signature(v)[0] in opened for v in (w,w[::-1])) for w in rem)
    grids=Counter(str(data[0]) for m,data in ratios.values())
    s=dict(stage=77,lower=len(known),upper=len(known)+2*len(rem),gap=2*len(rem),gain=2*len(ex),
           remaining_canonical=len(rem),canonical_exclusions=len(ex),canonical_realizations=0,
           ratio_pairs=len(ratios),ratio_grids=dict(grids),ratio_cells=stats['cells'],ratio_nodes=stats['nodes'],
           positive_controls=stats['control_words'],control_runs=stats['control_runs'],
           individual=len(trees),individual_steps=sum(counts.values()),graph=sum(waves),wave_sizes=waves,
           remaining_in_open_families=open_pairs,family_status=dict(statuses),newly_closed_oriented_families=closed)
    return s,counts,ex,sorted(rem),'\n'.join(table)+'\n'
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--unbounded',action='store_true');parser.parse_args()
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1);assert digest(ROOT/name)==h,name
    s,c,x,r,f=compute()
    assert s==read(ROOT/'summary.json') and c==read(R/'individual_counts.json')
    assert x==lines(R/'excluded_canonical.txt.gz') and r==lines(R/'unresolved_canonical.txt.gz')
    assert f==(R/'derivative_families.tsv').read_text()
    print(json.dumps(s,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
