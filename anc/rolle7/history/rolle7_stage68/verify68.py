"""Replay the stage-68 certificates and compare both the word and family partitions."""
import csv,gzip,json,sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from base68 import ROOT,PARENT,digest,positives,signature,lines
from verify67 import check_one
from graph68 import replay

def readjson(path):return json.loads(path.read_text())
def canonical(w):return min(w,w[::-1])
def window(ws):return ws|{w[::-1] for w in ws}
def graph(w,p,known,full):
    if p[0]=='reverse':w=w[::-1];p=p[1]
    assert p[0]=='finite2'
    return replay(w,p,known,full)
def validate_files():
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1);assert digest(ROOT/f)==h,f
def check_ind(item):
    w,m,blob=item
    row=json.loads(gzip.decompress(blob));assert row[:2]==[w,m]
    return check_one(row)
def result(workers=2):
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    rs=ROOT/'results';plan=readjson(rs/'plan.json')
    known=positives();base=set(lines(PARENT/'results/unresolved_canonical.txt.gz'))
    prior=readjson(PARENT/'summary.json')
    assert len(known)==prior['lower']==104792 and len(base)*2==prior['gap']==3250
    assert prior['upper']==len(known)+2*len(base)==108042
    assert all(w<w[::-1] for w in base) and known==window(known) and window(base).isdisjoint(known)
    rem=base.copy();individual={}
    with gzip.open(rs/'individual.jsonl.gz','rb') as f:
        for line in f:
            w,m,_=json.loads(line);assert w not in individual and w in base and m in ('R','reverse67','ellipse67','support66')
            individual[w]=(w,m,gzip.compress(line,compresslevel=1,mtime=0))
    counts={};waves=[];max_states=0;methods=Counter()
    for part in plan:
        if part['kind']=='individual':
            from strong57 import BOX,verified
            ws=part['words'];assert ws and len(set(ws))==len(ws) and set(ws)<=rem and set(ws)<=individual.keys()
            BOX.clear();verified(set(ws))
            with ProcessPoolExecutor(workers) as pool:
                for w,n in zip(ws,pool.map(check_ind,[individual[w] for w in ws])):
                    assert type(n)==int and n>0
                    counts[w]=n;methods[individual[w][1]]+=1
            BOX.clear();rem.difference_update(ws)
        else:
            assert part['kind']=='graph';ws=part['certificates'];assert ws and ws.keys()<=rem
            full=window(rem)
            for w,(p,count) in ws.items():
                n=graph(w,p,known,full);assert n==count and n>0,(w,n,count)
                max_states=max(n,max_states)
            methods['velocity68']+=len(ws);waves.append(len(ws));rem-=ws.keys()
    assert counts.keys()==individual.keys()
    def tails(words):return Counter(signature(v)[0] for v in words)
    certified=tails(known);old=tails(window(base));new=tails(window(rem))
    with (PARENT/'results/derivative_families.tsv').open() as f:fs=list(csv.DictReader(f,delimiter='\t'))
    assert len(fs)==len({r['tail'] for r in fs})==2706 and set(certified)|set(old)<={r['tail'] for r in fs}
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus68\tstatus67']
    tags=Counter();opened=set();closed=[]
    for row in fs:
        t=row['tail'];assert certified[t]==int(row['certified_oriented']) and old[t]==int(row['unknown_oriented'])
        tag='extends' if certified[t] else ('unresolved' if new[t] else 'does_not_extend')
        if tag!=row['status67']:assert row['status67']=='unresolved' and tag=='does_not_extend';closed.append(t)
        if tag=='unresolved':opened.add(t)
        tags[tag]+=1;table.append('\t'.join([t,str(certified[t]),str(new[t]),tag,row['status67']]))
    open_pairs=sum(any(signature(v)[0] in opened for v in (w,w[::-1])) for w in rem)
    excluded=base-rem
    assert len(excluded)==sum(methods.values())==sum(waves)+len(counts)
    summary=dict(stage=68,lower=len(known),upper=len(known)+2*len(rem),gap=2*len(rem),gain=2*len(excluded),remaining_canonical=len(rem),canonical_exclusions=len(excluded),canonical_realizations=0,individual=len(counts),graph=sum(waves),methods=dict(methods),wave_sizes=waves,max_graph_states=max_states,family_status=dict(tags),remaining_in_open_families=open_pairs,newly_closed_oriented_families=closed)
    return summary,counts,sorted(excluded),sorted(rem),'\n'.join(table)+'\n'
def main():
    validate_files();s,c,x,r,f=result(int(sys.argv[1]) if len(sys.argv)>1 else 2)
    assert s==readjson(ROOT/'summary.json') and c==readjson(ROOT/'results/individual_counts.json')
    assert x==lines(ROOT/'results/excluded_canonical.txt.gz') and r==lines(ROOT/'results/unresolved_canonical.txt.gz')
    assert f==(ROOT/'results/derivative_families.tsv').read_text()
    print(json.dumps(s,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
