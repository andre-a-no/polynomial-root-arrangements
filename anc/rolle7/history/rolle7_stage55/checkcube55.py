"""Dyadic intervals and exact Bernstein coefficients on the rational cubic chart."""
from cube55 import system
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from math import comb
from operator import add
def sites(pos,u,v,w):
    D=u*u-2*u+4
    x=[-2*D+3*u*u,D-6*u,D+6*u-3*u*u,-D,D,0]
    for k,t in [(6,v),(7,w)]:
        below=[i for i in range(k) if pos[i]<pos[k]]
        above=[i for i in range(k) if pos[i]>pos[k]]
        l=x[max(below,key=pos.__getitem__)] if below else -(k-3)*D
        r=x[min(above,key=pos.__getitem__)] if above else (k-3)*D
        x.append((1-t)*l+t*r)
    return x
def plus(p,q):return p[0]+q[0],p[1]+q[1]
def times(p,q):
    ns=[x*y for x in p for y in q];return min(ns),max(ns)
def average(rows):
    a,b=map(sum,zip(*rows));return F(a,len(rows)),F(b,len(rows))
def replay(w,mode,raw):
    order,lower,upper,signs,counts=system(w,tuple(map(int,mode[1:])))
    controls=set(signs);rootcount={(d,a,b):k for d,a,b,k in counts};rows=iter(raw.splitlines())
    def visit(box):
        op,*ss=next(rows).split();ids=tuple(map(int,ss))
        if op=='S':
            axis,=ids;assert 0<=axis<3;l,h=box[axis];m=(l+h)/2
            visit((*box[:axis],(l,m),*box[axis+1:]));visit((*box[:axis],(m,h),*box[axis+1:]));return
        l,h=box[0];probes=[tuple(sites(order,u,v,z) for u in (l,(l+h)/2,h)) for v,z in product(*box[1:])]
        @lru_cache(None)
        def gap(a,b):
            vals=[]
            for x,y,z in probes:
                A=x[b]-x[a];B=z[b]-z[a];vals.extend((A,B,2*(y[b]-y[a])-(A+B)/2))
            lo,hi=min(vals),max(vals)
            return max(lo,0) if order[a]<order[b] else lo,min(hi,0) if order[a]>order[b] else hi
        if op=='O':
            a,b=ids;ll,hh=gap(a,b);assert ll>hh;return
        origin=ids[0] if op=='H' else 5
        @lru_cache(None)
        def get(d,a,b):
            if d==3:
                parts=[[] for _ in range(4)]
                for mask in product((0,1),repeat=3):
                    r=(1,1)
                    for i,k in enumerate(mask):r=times(r,gap(i,b if k else a))
                    parts[sum(mask)].append(r)
                return tuple(map(average,parts))
            root={4:6,5:7,6:origin}[d]
            value=(0,0) if root==a else times(gap(root,a),tuple(map(sum,zip(*get(d-1,root,a)))))
            result=[value]
            for z in get(d-1,a,b):result.append(plus(result[-1],times(gap(a,b),z)))
            return tuple(result)
        if op=='V':
            assert ids in controls;d,a,b,t=ids;ll,hh=get(d,a,b)[abs(t)-1];assert hh<0 if t>0 else ll>0;return
        if op=='R':
            d,a,b=ids;target=rootcount[ids];state={0:0}
            for ll,hh in get(d,a,b):
                nxt={}
                for last,n in state.items():
                    for sg,ok in [(-1,ll<0),(0,ll<=0<=hh),(1,hh>0)]:
                        if ok:
                            key=sg or last;nxt[key]=max(nxt.get(key,-1),n+int(last*sg<0))
                state=nxt
            assert max(state.values())<target;return
        assert op=='H';f,g=ids[:4],ids[4:];assert f in lower and g in upper
        def value(t):
            a,b,i,j=t;return average(get(6,a,b)[i:j])
        assert value(f)[0]>value(g)[1]
    visit(((F(0),F(1)),)*3);assert next(rows,None) is None
    return len(raw.splitlines())
