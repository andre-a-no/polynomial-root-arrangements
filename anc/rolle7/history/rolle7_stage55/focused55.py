"""Longer exact searches in the open derivative families with the fewest remaining words."""
from base55 import *
from exact55 import anchors,solve
from concurrent.futures import ProcessPoolExecutor
def run():
    base=words();support={r['tail']:int(r['unknown_oriented']) for r in csv.DictReader((S54/'results/derivative_families.tsv').open(),delimiter='\t') if r['status54']=='unresolved'}
    def priority(w):return min(support.get(signature(x)[0],10000) for x in (w,w[::-1])),len(anchors(w,True)),w
    n,timeout,jobs=map(int,sys.argv[1:]);d=W/'focused';d.mkdir(exist_ok=True)
    words0=sorted([w for w in base if priority(w)[0]<10000],key=priority)[:n]
    with ProcessPoolExecutor(jobs)as pool,(d/'answers.jsonl').open('w')as f:
        for i,(w,answer,model) in enumerate(pool.map(solve,((w,True,timeout) for w in words0))):
            print(json.dumps([w,answer,model]),file=f,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(words0))+'\n')
if __name__=='__main__':run()
