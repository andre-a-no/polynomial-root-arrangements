"""Known realizations for the graph encodings and exact marked power-sum inequalities."""
from base67 import *
from math import floor,ceil,comb
from fractions import Fraction
from verify67 import replay_graph
def controls(waves):
    from control59 import select
    from control62 import known_words
    from graphcontrol64 import adapt
    from support66 import polynomial
    import distance67,ellipse67,root57
    from grid60 import grid
    known,b=dataset();xs=select(known,b);held=xs|{w[::-1]for w in xs};available=b|{w[::-1] for w in b}|held;k=known-held
    records={}
    for wave in waves:
        for w,(p,c) in wave.items():
            if p[0]=='reverse':w=w[::-1];p=p[1]
            records.setdefault(json.dumps(p),(w,p))
    probes=0;covered=set()
    for v in sorted(held):
        for w,p in records.values():
            if p[0] in ('finite2','terminal67','turn2','anchors','manyjets','endpoint','order_finite2','order_turn2'):
                slots=adapt(v,w,'finite2' if p[0]=='terminal67' else p[0],p[-1])
                if slots is None:continue
                q=[*p[:-1],slots]
            elif p[0] in ('static67','two','jet','direction','freefinite','freejets'):q=p
            else:continue
            assert not replay_graph(v,q,k,available);probes+=1;covered.add(v)
    checked=[0,0];orientation=0
    q=1024
    with grid(q):
        for w,pts in known_words(8):
            orientation+=1
            r=[((a+b)/2).limit_denominator(100000) for d,(a,b) in zip(w,pts) if d=='0']
            assert all(a<=v<=b for v,(a,b) in zip(r,[pt for d,pt in zip(w,pts) if d=='0']))
            coef=polynomial(r)[::-1]
            z=[coef[j]/(comb(7,j)*root57.B[j-3]) for j in range(3,8)]
            allpts=pts+[(u,u) for u in z]
            for pad in (3,47):
                l=[floor(x*q)-pad for x,y in pts];h=[ceil(y*q)+pad for x,y in pts]
                dist=distance67.distances(w,l,h);assert dist is not None
                for tag,row in [(0,r) for r in distance67.rows(w,l,h,q,dist)]+[(1,r) for r in ellipse67.rows(w,l,h,q)]:
                    r=list(row)
                    for d in set(w):
                        ix=[i for i,c in enumerate(w) if c==d];u=r[ix[-1]]
                        if u and sum(r[i]==u for i in ix)>len(ix)/2:
                            for i in ix:r[i]-=u
                    lo=r[-1]+sum(a*(x if a>0 else y) for a,(x,y) in zip(r,allpts) if a)
                    assert lo>=0,(w,lo);checked[tag]+=1
    return dict(held_pairs=len(xs),held_orientations_tested=len(covered),graph_checks=probes,distance_rows=checked[0],ellipse_rows=checked[1],rational_orientations=orientation,false_exclusions=0)
if __name__=='__main__':print(json.dumps(controls(json.loads((ROOT/'results/graphs.json').read_text()))))
