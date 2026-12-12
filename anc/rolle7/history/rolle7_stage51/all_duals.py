from base51 import *
from support50 import check as shape
from distances import check as dist
from concurrent.futures import ProcessPoolExecutor
import time,os
def count(path):
    chk=dist if path.parent.name=='distance_lp' else lambda w,p:shape(w,p,True)
    n=0;m=0
    with gzip.open(path,'rt')as f:
        for word,proof in map(json.loads,f):chk(word,proof);n+=1;m+=len(proof)
    return n,m
def run():
    tally={}
    for name in ['newlp','distance_lp']:
        if not (P/'stage50.zip').is_file():
            marker=P/('lp.done' if name=='newlp' else 'distance_lp.done')
            while not marker.exists():time.sleep(2)
        with ProcessPoolExecutor(4)as pool:ds=list(pool.map(count,sorted((P/name).glob('*.gz'))))
        tally[name]=[sum(x) for x in zip(*ds)]
        print(name,tally[name],flush=True)
    return tally
if __name__=='__main__':print(json.dumps(run()),flush=True)
