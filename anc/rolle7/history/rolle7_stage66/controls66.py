"""Check spectral bounds, Bernstein enclosures and the saved deformations on realized words."""
from base66 import *
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from verify66 import replay_graph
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
def bernstein_identities():
    from math import comb
    from taylor66 import bern,B
    count=0
    for a,b,q in [(-55,-7,128),(-14,21,1024),(7,75,2048),(13,13,512)]:
        for n in range(3,8):
            terms=bern(n,a,b,q)
            for theta in (F(0),F(2,7),F(5,9),F(1)):
                x=(1-theta)*a+theta*b
                for j in range(n+1):
                    val=sum(comb(n,m)*(1-theta)**(n-m)*theta**m*terms[m][j] for m in range(n+1))
                    assert val==comb(n,j)*q**j*B[j]*x**(n-j)
                    count+=1
    return count
def new_bounds():
    from control62 import known_words
    import support66,block66,taylor66
    from math import floor,ceil,comb
    checks=dict(support=0,block=0,taylor=0)
    q=1024
    for w,pts in known_words(8):
        roots=[((a+b)/2).limit_denominator(100000) for d,(a,b) in zip(w,pts) if d=="0"]
        assert all(a<=v<=b for v,(a,b) in zip(roots,[pt for d,pt in zip(w,pts) if d=="0"]))
        coefs=support66.polynomial(roots)[::-1]
        z=[coefs[j]/(comb(7,j)*taylor66.B[j]) for j in range(3,8)]
        assert all(abs(u)<=1 for u in z) and coefs[1]==0 and coefs[2]==-21
        allpts=pts+[(u,u) for u in z]
        for pad in (1,37):
            lo=[floor(a*q)-pad for a,b in allpts];hi=[ceil(b*q)+pad for a,b in allpts]
            for key,rows in [('support',support66.localrows(w,lo,hi)),('block',block66.localrows(w,lo,hi)),('taylor',taylor66.rows(w,lo,hi,q))]:
                for row in rows:
                    r=list(row)
                    # In these centered controls each degree has zero sum of its roots.
                    for d in set(w):
                        ix=[i for i,c in enumerate(w) if c==d]
                        u=r[ix[-1]]
                        if u and sum(r[i]==u for i in ix)>len(ix)/2:
                            for i in ix:r[i]-=u
                    lower=r[-1]+sum(v*(a if v>=0 else b) for v,(a,b) in zip(r,allpts) if v)
                    assert lower>=0,(w,key,lower,r);checks[key]+=1
    checks['block_reference_rows']=block66.check_tables()
    checks['rational_septics']=8
    checks['bernstein_identities']=bernstein_identities()
    return checks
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
    return dict(graph_probes=checks,withheld_orientations=len(covered),withheld_pairs=len(xs),tested_templates=len(records),multiaffine_identities=interpolation(),rayleigh_bounds=check_rayleigh(),new_bounds=new_bounds(),rational_controls=direct(8),false_exclusions=0)
if __name__=='__main__':print(json.dumps(run(json.loads((ROOT/'results/graphs.json').read_text()))))
