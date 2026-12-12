"""Audit all rounded projection certificates and retain them for the next stage."""
from pathlib import Path
import gzip,lzma,json,sys
from concurrent.futures import ProcessPoolExecutor
from verify_lp49 import certified
def chunk(records):
    out=[]
    for line in records:
        w,cs=json.loads(line);v=certified(w,cs);out.append((w,len(cs)))
    return out
def audit(data,expected):
    def chunks():
        batch=[]
        with lzma.open(data,'rt')as f:
            for line in f:
                batch.append(line)
                if len(batch)==12:yield batch;batch=[]
            if batch:yield batch
    seen={};n=0
    # Bounded batches prevent reading the entire decompressed catalogue into memory.
    from itertools import islice
    it=chunks()
    with ProcessPoolExecutor(4) as pool:
        while group:=list(islice(it,16)):
            for out in pool.map(chunk,group):
                for w,k in out:
                    assert w not in seen;seen[w]=True;n+=k
    assert set(seen)==set(expected)
    print(len(seen),'words;',n,'individually verified integer support certificates',flush=True)
if __name__=='__main__':
    d=Path(__file__).resolve().parent
    if len(sys.argv)==1 and (d/'lp/done').exists():
        data=d/'support_all.jsonl.xz'
        with lzma.open(data,'wb',preset=2)as dest:
            for f in sorted((d/'lp').glob('*.jsonl.gz')):
                with gzip.open(f,'rb')as src:
                    while block:=src.read(1048576):dest.write(block)
        base=(d/'base.txt').read_text().split()
    else:
        data=d/'runs/support_all.jsonl.xz'
        with gzip.open(d/'runs/stage48_base.gz','rt')as f:base=f.read().split()
    audit(data,base)
