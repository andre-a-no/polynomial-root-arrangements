"""Test the added interval constraints on rational real-rooted septics."""
from importlib import import_module
from math import floor,ceil
from control62 import known_words
def run(methods):
    selected=sorted(methods&{'product71','divided71'})
    if not selected:return {'orientations':0,'rows':{}}
    counts={m:0 for m in selected};u=10**22;q=2048;n=0
    for w,pts in known_words(8):
        n+=1
        fl=[floor(a*u) for a,b in pts];ce=[ceil(b*u) for a,b in pts]
        for pad in (0,81):
            l=[floor(a*q)-pad for a,b in pts];h=[ceil(b*q)+pad for a,b in pts]
            for name in selected:
                module=import_module(name)
                rows=module.rows(w,l,h,q)
                for row in rows:
                    assert not any(row[28:33])
                    top=row[-1]*u+sum(v*(ce[i] if v>=0 else fl[i]) for i,v in enumerate(row[:28]))
                    assert top>=0,(name,w,tuple(row))
                counts[name]+=len(rows)
    assert n==16
    return {'orientations':n,'rows':counts}

def graphs(waves,known,base):
    import random,json
    from graphcontrol64 import adapt,CUSTOM
    from graph68 import replay as finite
    from verify67 import replay_graph
    from vertical62 import replay as vertical
    records={}
    for wave in waves:
        for w,(p,count) in wave.items():
            if p[0]=='reverse':w=w[::-1];p=p[1]
            records.setdefault(json.dumps(p),(w,p))
    if not records:return {'patterns':0,'oriented_examples':0,'attempts':0}
    can={min(w,w[::-1]) for w in known};near=set()
    for w in base:
        for j in range(27):
            other=w[:j]+w[j+1]+w[j]+w[j+2:]
            if other in known:near.add(min(other,other[::-1]))
    rng=random.Random(710713)
    held=set(rng.sample(sorted(near),min(64,len(near))))
    held.update(rng.sample(sorted(can-held),128-len(held)))
    held|={w[::-1] for w in held};training=known-held
    full=base|{w[::-1] for w in base}|held
    cnt=0;tested=set()
    for source,p in records.values():
        for w in sorted(held):
            check=finite if p[0]=='finite2' else (vertical if p[0]=='vertical' else replay_graph)
            if p[0]=='drop71':
                from drop71 import replay as check
            if p[0] in CUSTOM or p[0]=='drop71':
                a=adapt(w,source,p[0],p[-1])
                if a is None:continue
                q=[*p[:-1],a]
            else:q=p
            assert check(w,q,training,full)==0,(w,q)
            tested.add(w);cnt+=1
    assert cnt and tested
    return {'patterns':len(records),'oriented_examples':len(tested),'attempts':cnt}
