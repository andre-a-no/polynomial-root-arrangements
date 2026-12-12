"""Necessary monotone paths under vertical translation of the original polynomial."""
from base57 import *
import io
from functools import lru_cache
from collections import Counter
@lru_cache(1)
def positives():
    # The complete witness ledger is contained in the nested prior checkpoints.
    from base56 import S49
    pos=set()
    with zipfile.ZipFile(S49/'stage48.zip')as origin:
        z=origin
        for n in range(48,44,-1):
            prefix=f'rolle7_stage{n}/'
            if n>45:
                rows=z.read(prefix+'results/positive.jsonl').splitlines()
            else:
                rows=[]
                for name in ['inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz']:
                    rows+=gzip.decompress(z.read(prefix+name)).splitlines()
            for s in rows:
                w=json.loads(s)['word'];pos.update([w,w[::-1]])
            if n>45:z=zipfile.ZipFile(io.BytesIO(z.read(prefix+f'stage{n-1}.zip')))
    assert len(pos)==104792
    status=Counter(signature(w)[0] for w in pos)
    for r in csv.DictReader((PARENT/'results/derivative_families.tsv').open(),delimiter='\t'):assert status[r['tail']]==int(r['certified_oriented'])
    return pos
def transitions(w,sg):
    near=[];end=False
    for i,c in enumerate(w):
        if c!='0':continue
        slope=(-1)**w[i+1:].count('0');step=sg*slope;j=i+step
        if not 0<=j<len(w):continue
        if w[j]=='1':
            other=j+step
            if 0<=other<len(w) and w[other]=='0':end=True
        elif w[j]!='0':
            a,b=sorted((i,j));near.append(w[:a]+w[b]+w[a]+w[b+1:])
    return end,near
def closure(remaining=None):
    known=positives();ws=set(pending()) if remaining is None else set(remaining)
    full=known|ws|{w[::-1] for w in ws}
    while True:
        bad=set()
        for sg in (-1,1):
            @lru_cache(None)
            def path(w):
                if w in known:return True
                end,adj=transitions(w,sg)
                return end or any(v in full and path(v) for v in adj)
            bad.update(w for w in full-known if not path(w))
        if not bad:return ws-{min(w,w[::-1]) for w in full-known}
        assert bad=={w[::-1] for w in bad};full-=bad
if __name__=='__main__':
    d=WORK/'paths';d.mkdir(exist_ok=True);bad=closure();(d/'words').write_text('\n'.join(sorted(bad)));print(len(bad))
