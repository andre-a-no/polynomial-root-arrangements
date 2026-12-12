"""Verify joint coefficient interpolation and test the saved deformations on known words."""
from base65 import *
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from verify65 import replay_graph
def interpolation():
    from cornerhull65 import coefficients
    rr=Random(651207);checks=0
    for _ in range(24):
        for n in range(3,8):
            left=sorted(rr.sample(range(-50,50),n));right=[x+rr.randrange(1,8) for x in left]
            theta=[F(rr.randrange(1,19),19) for x in left]
            pt=[x+t*(y-x) for x,y,t in zip(left,right,theta)];sums=[F(0)]*(n+1)
            for pick in product((0,1),repeat=n):
                weight=prod(t if b else 1-t for t,b in zip(theta,pick))
                cs=coefficients([y if b else x for x,y,b in zip(left,right,pick)])
                for j,v in enumerate(cs):sums[j]+=weight*v
            assert sums==coefficients(pt);checks+=len(sums)
    return checks
def check_rayleigh():
    from control62 import known_words
    from rayleigh65 import rows
    count=0
    for w,pts in known_words(8):
        for row in rows(w):
            value=sum(a*(left if a>=0 else right) for a,(left,right) in zip(row,pts) if a)
            assert value>=0
            count+=1
    return count
def run(waves):
    from control59 import select
    from graphcontrol64 import adapt
    from control63 import run as direct
    known,b=dataset();xs=select(known,b);withheld=xs|{w[::-1] for w in xs};full=b|{w[::-1]for w in b}|withheld;k=known-withheld
    records={}
    for wave in waves:
        for w,(p,c) in wave.items():
            if p[0]=='reverse':w=w[::-1];p=p[1]
            records.setdefault(json.dumps(p), (w,p))
    checks=0;covered=set()
    for w in sorted(withheld):
        for src,p in records.values():
            typ=p[0]
            if typ in ('two','jet','direction','freefinite','freejets'):q=p
            elif typ in ('finite2','pinned','turn2','anchors','manyjets','endpoint','order_finite2','order_turn2'):
                m=adapt(w,src,typ,p[-1])
                if m is None:continue
                q=[*p[:-1],m]
            else:continue
            assert not replay_graph(w,q,k,full),(w,q)
            checks+=1;covered.add(w)
    return dict(graph_probes=checks,withheld_orientations=len(covered),withheld_pairs=len(xs),tested_templates=len(records),multiaffine_identities=interpolation(),rayleigh_bounds=check_rayleigh(),rational_controls=direct(8),false_exclusions=0)
if __name__=='__main__':print(json.dumps(run(json.loads((ROOT/'results/graphs.json').read_text()))))
