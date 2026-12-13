"""Reproduce the exact degree-seven exclusions, family table and both bounds."""
import argparse
import csv
import gzip
import json
import multiprocessing
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext

import numpy as np
from base73 import ROOT,PARENT,digest,lines,positives,signature
from cells73 import check as check_cell,pattern
from strong57 import BOX,verified
from verify71 import individual as prior_individual
from verify72 import graph

RESULTS=ROOT/'results'

def read(path):
    return json.loads(path.read_text())

def both(words):
    return set(words)|{w[::-1] for w in words}

def individual(row):
    w,method,p=json.loads(gzip.decompress(row))
    if method in ('R','reverse67'):
        return prior_individual(row)
    if method=='triple73':
        from triples73 import replay
        from reflect64 import reflected
        f,tree=p
        assert type(f) is bool
        with reflected(w) if f else nullcontext(w) as v:
            n=replay(v,tree)
        assert n>0
        return w,n
    raise ValueError(method)

def pack_sign(s):
    return sum((1<<j if v>0 else 1<<(j+8) if v<0 else 0) for j,v in enumerate(s))

def controls(known,templates):
    # Independently match each excluded three-root sign pattern in every known word.
    tests=sorted({tuple(pack_sign(s) for s in t) for t in templates})
    known=sorted(known)
    for begin in range(0,len(known),1536):
        group=known[begin:begin+1536]
        d=np.frombuffer(''.join(group).encode(),dtype=np.uint8).reshape(-1,28)-48
        pos=np.zeros(d.shape,dtype=np.uint16)
        neg=np.zeros_like(pos)
        for k in range(8):
            match=d==k
            right=np.cumsum(match[:,::-1],axis=1)[:,::-1]-match
            pos|=((~match)&((right%2)==0)).astype(np.uint16)<<k
            neg|=((~match)&((right%2)!=0)).astype(np.uint16)<<k
        code=pos|(neg<<8)
        for a,b,c in tests:
            left=np.logical_or.accumulate(code==a,axis=1)
            right=np.logical_or.accumulate((code==c)[:,::-1],axis=1)[:,::-1]
            assert not np.any(left[:,:-2]&(code[:,1:-1]==b)&right[:,2:]), (a,b,c)
    return len(known),len(tests)

def compute(workers):
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    from cone73 import rays as cofactor_rays
    from velocity68 import rays as kernel_rays
    assert set(cofactor_rays())==set(kernel_rays())
    from quick73 import basis_controls
    checked_basis=basis_controls()
    known=positives()
    base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    prev=read(PARENT/'summary.json')
    assert prev['lower']==len(known)==104792 and prev['upper']==107352
    assert known==both(known) and len(base)==1280 and all(w<w[::-1] for w in base)
    assert not known&both(base) and len(known)+2*len(base)==prev['upper']
    cells=read(RESULTS/'three_point.json')
    assert cells.keys()<=base
    cellsteps=0;patterns=set();linear_count=0
    for w,rec in cells.items():
        cellsteps+=check_cell(w,rec)
        patterns.add(pattern(w,rec[0]))
        if rec[1]!=['empty'] and any(f[0]=='L' for f in rec[1][1]):linear_count+=1
    ncontrols,npatterns=controls(known,patterns)
    rem=base-cells.keys()
    rows={}
    with gzip.open(RESULTS/'individual.jsonl.gz','rb') as stream:
        for line in stream:
            w,m,_=json.loads(line)
            assert w in rem and w not in rows
            rows[w]=gzip.compress(line,mtime=0)
    BOX.clear();verified(set(rows))
    with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context('fork')) as pool:
        counts=dict(pool.map(individual,rows.values()))
    assert counts.keys()==rows.keys()
    rem-=rows.keys()
    wave_sizes=[]
    for wave in read(RESULTS/'graphs.json'):
        assert wave and wave.keys()<=rem
        full=both(rem)
        for w,(p,n) in wave.items():
            assert n>0 and graph(w,p,known,full)==n
        wave_sizes.append(len(wave));rem-=wave.keys()
    ex=sorted(base-rem)
    assert len(ex)==len(cells)+len(rows)+sum(wave_sizes)
    freq=lambda ws:Counter(signature(v)[0] for v in ws)
    positive,old,new=freq(known),freq(both(base)),freq(both(rem))
    with (PARENT/'results/derivative_families.tsv').open() as f:
        families=list(csv.DictReader(f,delimiter='\t'))
    tails={v['tail'] for v in families}
    assert len(tails)==len(families)==2706 and set(positive)|set(old)<=tails
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus73\tstatus72']
    statuses=Counter();opened=set();closed=[]
    for entry in families:
        tail=entry['tail'];prior=entry['status72']
        assert old[tail]==int(entry['unknown_oriented']) and positive[tail]==int(entry['certified_oriented'])
        status='extends' if positive[tail] else ('unresolved' if new[tail] else 'does_not_extend')
        if status!=prior:
            assert prior=='unresolved' and status=='does_not_extend'
            closed.append(tail)
        if status=='unresolved':opened.add(tail)
        statuses[status]+=1
        table.append('\t'.join(map(str,(tail,positive[tail],new[tail],status,prior))))
    open_pairs=sum(any(signature(v)[0] in opened for v in (w,w[::-1])) for w in rem)
    s=dict(stage=73,lower=len(known),upper=len(known)+2*len(rem),gap=2*len(rem),gain=2*len(ex),
           remaining_canonical=len(rem),canonical_exclusions=len(ex),canonical_realizations=0,
           ray_count=4110,bernstein_identity_controls=checked_basis,three_point=len(cells),three_point_linear=linear_count,three_point_checks=cellsteps,
           sign_patterns=npatterns,realized_controls=ncontrols,individual=len(rows),
           individual_steps=sum(counts.values()),graph=sum(wave_sizes),wave_sizes=wave_sizes,
           remaining_in_open_families=open_pairs,family_status=dict(statuses),newly_closed_oriented_families=closed)
    return s,counts,ex,sorted(rem),'\n'.join(table)+'\n'

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1:parser.error('workers must be positive')
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1);assert digest(ROOT/name)==h,name
    s,c,x,r,f=compute(args.workers)
    assert s==read(ROOT/'summary.json') and c==read(RESULTS/'individual_counts.json')
    assert x==lines(RESULTS/'excluded_canonical.txt.gz') and r==lines(RESULTS/'unresolved_canonical.txt.gz')
    assert f==(RESULTS/'derivative_families.tsv').read_text()
    print(json.dumps(s,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
