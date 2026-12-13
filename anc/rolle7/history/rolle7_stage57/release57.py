"""Recompute the incremental classification and all derivative family counts."""
from base57 import *
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from graph57 import positives,replay_waves

def status(base,individual,waves):
    excluded={w for w,mode,proof in individual}
    assert len(excluded)==len(individual) and excluded<=base
    rem=base-excluded
    path=replay_waves(rem,waves)
    rem-=path;excluded|=path
    def orientations(words):
        return Counter(signature(v)[0] for w in words for v in (w,w[::-1]))
    previous=list(csv.DictReader((PARENT/'results/derivative_families.tsv').open(),delimiter='\t'))
    assert len(previous)==len(set(r['tail'] for r in previous))==2706
    avail=orientations(base);still=orientations(rem);cert=Counter(signature(v)[0] for v in positives())
    families=Counter();opened=set();table=['tail\tcertified_oriented\tunknown_oriented\tstatus57\tstatus56']
    for r in previous:
        t=r['tail'];assert avail[t]==int(r['unknown_oriented']) and cert[t]==int(r['certified_oriented'])
        label='extends' if cert[t] else 'unresolved' if still[t] else 'does_not_extend'
        families[label]+=1
        if label=='unresolved':opened.add(t)
        table.append(f"{t}\t{cert[t]}\t{still[t]}\t{label}\t{r['status56']}")
    n=sum(any(signature(t)[0] in opened for t in (w,w[::-1])) for w in rem)
    lower=len(positives());gap=2*len(rem);upper=lower+gap
    prev=json.loads((PARENT/'summary.json').read_text())
    assert [prev[k] for k in ('lower','upper','gap')]==[104792,110418,5626]
    assert len(base)==len(pending())==2813 and all(w<w[::-1] for w in base)
    modes=Counter(m for _,m,_ in individual)
    graphs=Counter(x[0] for wave in waves for x in wave.values())
    result=dict(stage=57,lower=lower,upper=upper,gap=gap,gain=prev['gap']-gap,remaining_canonical=len(rem),canonical_exclusions=len(excluded),canonical_realizations=0,individual=len(individual),graph=len(path),modes=dict(sorted(modes.items())),graph_modes=dict(sorted(graphs.items())),wave_sizes=list(map(len,waves)),family_status=dict(families),remaining_in_open_families=n)
    return result,excluded,rem,'\n'.join(table)+'\n'

def replay(nworkers):
    assert __debug__ and nworkers>=1
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        dig,name=line.split('  ',1)
        with (ROOT/name).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==dig,name
    from generic57 import check
    assert check()==json.loads((ROOT/'generic.json').read_text())
    from verify57 import prepare,runone
    r=ROOT/'results'
    xs=list(map(json.loads,lines(r/'individual.jsonl.gz')))
    prepare(xs)
    with ProcessPoolExecutor(nworkers) as pool:
        for x,units in zip(xs,pool.map(runone,xs)):
            assert type(units)==int and units>0,x[:2]
    base=set(pending());waves=json.loads((r/'graph.json').read_text())
    m,exc,rem,fam=status(base,xs,waves)
    assert m==json.loads((ROOT/'summary.json').read_text())
    assert sorted(rem)==lines(r/'unresolved_canonical.txt.gz') and sorted(exc)==lines(r/'excluded_canonical.txt.gz')
    assert fam==(r/'derivative_families.tsv').read_text()
    assert not (set(positives()) & (base|{w[::-1] for w in base}))
    print(json.dumps(m,ensure_ascii=False),flush=True)
if __name__=='__main__':replay(int(sys.argv[1]) if len(sys.argv)>1 else 4)
