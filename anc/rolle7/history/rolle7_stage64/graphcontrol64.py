"""Known realizations withheld from the graph; exact audits of polynomial signs."""
from base64_stage import *
from verify64 import replay_graph
from control59 import select
from fractions import Fraction as F
from itertools import product
from math import comb
from functools import lru_cache
import random
CUSTOM={'anchors','pinned','turn2','finite2','freefinite','finitejets','freejets'}
def sturm(poly):
    import sympy as sp
    from finite64 import signs
    inside,on=signs(poly)
    x=sp.symbols('x');p=sp.Poly.from_list(list(reversed(poly)),x);ct=0
    for d in range(7):
        for j in (0,1):assert on[j][d]==(int(sp.sign(p.eval(j))),)*2
        if p.is_zero:assert all(s[d]==(0,0) for s in inside)
        else:
            q=p.sqf_part()
            for a in (0,1):
                if q.eval(a)==0:q=q.exquo(sp.Poly(x-a,x))
            for z,(a,b,t) in enumerate(((-sp.oo,0,-1),(0,1,sp.Rational(1,2)),(1,sp.oo,2))):
                l,h=inside[z][d]
                if l==h:assert int(sp.sign(p.eval(t)))==l and (q.degree()==0 or q.count_roots(a,b)==0);ct+=1
        p=p.diff()
    return ct
def evaluate(program):
    from jetcheck59 import check_signs
    sec,on=check_signs(program);m=len(on);ct=0
    for gaps in ([F(1)]*(m-1),[F(2*i+3,i+4) for i in range(m-1)],[F((i+2)**3,7) for i in range(m-1)]):
        a=[F(0)]
        for v in gaps:a.append(a[-1]+v)
        coef=[F(1)]
        def at(x):return sum(c*x**t for t,c in enumerate(coef))
        for op in program[::-1]:
            knot=a[abs(op)-1]
            if op>0:
                coef=[F(0)]+[v/j for j,v in enumerate(coef,1)];coef[0]=-at(knot)
            else:coef=[l-knot*r for l,r in zip([F(0)]+coef,coef+[F(0)])]
        points=[a[0]-1]+[(x+y)/2 for x,y in zip(a,a[1:])]+[a[-1]+1]+a
        for d in range(7):
            for x,row in zip(points,sec+on):
                v=at(x);s=int(v>0)-int(v<0);assert row[d][0]<=s<=row[d][1];ct+=1
            coef=[i*v for i,v in enumerate(coef) if i]
    return ct
def adapt(w,source,typ,anchors):
    if typ in ('freejets','freefinite'):return anchors
    pos=[j for j,h in enumerate(anchors) if h%2]
    choices=[[2*i+1 for i,c in enumerate(w) if c==source[anchors[j]//2]]for j in pos]
    ps=min((v for v in product(*choices) if all(a<b for a,b in zip(v,v[1:]))),default=None,key=lambda v:sum(abs(u-anchors[j]) for j,u in zip(pos,v)))
    if ps is None:return None
    d=dict(zip(pos,ps));out=[]
    for j,h in enumerate(anchors):
        if j in d:out.append(d[j]);continue
        l=max([(v+1)//2 for i,v in d.items()if i<j]+[0]);r=min([v//2 for i,v in d.items()if j<i]+[28])
        out.append(2*min(r,max(l,h//2)))
    return out
def fixture():
    # F_t=x((1-t)x-1+3t) times a fixed quintic with five distinct positive roots.
    def other(t):return (1-3*t)/(1-t)
    for t,sg in [(F(1,4),1),(F(2,5),-1)]:
        roots=sorted([F(0),other(t),2,3,4,5,6]);assert len(set(roots))==7 and (1 if other(t)>0 else -1)==sg
    assert other(F(1,3))==0
    return 1
def check(waves):
    known,base=dataset();xs=select(known,base);words=sorted(xs|{w[::-1] for w in xs});withheld=set(words);rr=random.Random(640929);rr.shuffle(words)
    k=known-withheld;full=base|{w[::-1]for w in base}|withheld
    shapes=set();records=[];covered=set();checks=0
    for wave in waves:
        for w,(p,c) in sorted(wave.items()):
            if p[0]=='reverse':w=w[::-1];p=p[1]
            if p[0] not in CUSTOM:continue
            kind,z,g,anchors=p;typ='jet' if kind in ('anchors','finitejets','freejets') else 'polynomial'
            shapes.add((typ,tuple(z)));records.append((w,p))
    symbols=sum(sturm(z)for kind,z in shapes if kind=='polynomial')
    evals=sum(evaluate(z)for kind,z in shapes if kind=='jet')
    for num,(w,(kind,z,g,a)) in enumerate(records):
        for it in range(max(20,(len(words)+len(records)-1)//max(1,len(records))+2)):
            v=words[(20*num+it)%len(words)]
            b=adapt(v,w,kind,a)
            if b is None:continue
            assert replay_graph(v,[kind,z,g,b],k,full)==0,(w,kind,z,a,v,b)
            covered.add(v);checks+=1
    assert len(covered)==len(words) and checks>=len(words)
    return dict(withheld_pairs=len(xs),withheld_oriented=len(covered),control_searches=checks,distinct_shapes=len(shapes),sturm_signs=symbols,program_evaluations=evals,pinned_root_crossing_controls=fixture(),false_exclusions=0)
if __name__=='__main__':print(json.dumps(check(json.loads((ROOT/'results/graphs.json').read_text()))))
