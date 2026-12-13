"""Exact Bernstein replay using integer coefficients and a complete binary proof tree."""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial,prod,gcd
from base55 import *
from cone55 import system,constraints as old_constraints
from mixed55 import layout,spec,build,constraints,cuts
from shape_bounds50 import vectors
from verify_lp49 import dirs
@lru_cache(None)
def basis(n,d):
    exp=tuple(tuple(s.count(i) for i in range(n)) for s in combinations_with_replacement(range(n),d))
    return exp,{s:i for i,s in enumerate(exp)}
@lru_cache(None)
def branch(n,d,a,b):
    from math import comb
    exps,slot=basis(n,d);terms=[]
    for s in exps:
        m=s[a];q=list(s);r=[]
        for h in range(m+1):
            r.append((slot[tuple(q)],(1<<(d-m))*comb(m,h)));q[a]-=1;q[b]+=1
        terms.append(r)
    return terms
def primitive(v):
    g=gcd(*v)
    return tuple(x//g for x in v) if g>1 else tuple(v)
def descend(n,d,v,a,b):
    return primitive([sum(v[i]*w for i,w in rr) for rr in branch(n,d,a,b)])
def elevate(n,d,v,k):
    for j in range(d,k):
        exps,_=basis(n,j+1);_,idx=basis(n,j);out=[]
        for e in exps:
            s=0
            for i,c in enumerate(e):
                if c:
                    p=list(e);p[i]-=1;s+=c*v[idx[tuple(p)]]
            out.append(s)
        v=primitive(out)
    return v
def inputs(w,mode,support,qbounds,extra=()):
    if mode.startswith('r') or mode.startswith('bm'):
        if mode.startswith('r'):
            from rational55 import system as rs, constraints as rc
            a=tuple(map(int,mode[1:]));ps=rs()[0];ok=set(rc(w,a))
            def get(idx):
                assert idx in ok
                d,v,ex=ps[abs(idx)-1]
                return d,tuple((1 if idx>0 else -1)*x*prod(factorial(i) for i in e) for x,e in zip(v,ex))
            return 4,get
        from bern55 import build as bb,lists
        base,ranks=spec(mode[1:]);geom,pos=layout(w,base,ranks);ps=bb(base,geom)[0];N=len(ps)
        rules,lo,hi=map(set,lists(w,base,ranks));rows=cuts(w,base,ranks,support,qbounds)
        def get(idx):
            if idx>=1000000000:
                a,b=divmod(idx-1000000000,10000)
                assert a in lo and b in hi and ps[a-1][0]==ps[b-1][0]==6
                return 6,tuple(y-x for x,y in zip(ps[a-1][1],ps[b-1][1]))
            if idx>N:
                assert idx<=N+len(rows);return 1,tuple(rows[idx-N-1])
            assert idx in rules;d,v=ps[abs(idx)-1];return d,v if idx>0 else tuple(-x for x in v)
        return len(pos)-2,get
    if mode.startswith('cone'):
        base=int(mode[-1]);dim=6-base;polys=system(base)[0];rules=old_constraints(w,base)
        directions,ds=(vectors(),support) if base==2 else (dirs(),qbounds)
        rows=[tuple(65536*i-b for i in a) for a,b in zip(directions,ds) if b>min(a)*65536]
    else:
        base,ranks=spec(mode);geo,points=layout(w,base,ranks);dim=len(points)-2
        polys=build(base,geo,mode.startswith('z'))[0];rules=constraints(w,base,ranks,mode.startswith('z'));rows=cuts(w,base,ranks,support,qbounds)
    rows=[*rows,*extra];N=len(polys);allowed=set(rules)|{N+j+1 for j in range(len(rows))}
    def get(idx):
        assert idx in allowed,idx
        if idx>N:return 1,tuple(rows[idx-N-1])
        d,v,ex=polys[abs(idx)-1];sg=1 if idx>0 else -1
        return d,tuple(sg*i*prod(factorial(k) for k in e) for i,e in zip(v,ex))
    return dim,get
def replay(w,mode,raw,s,q,extra=()):
    n,get=inputs(w,mode,s,q,extra)
    return run_tree(w,mode,n,get,raw)
def run_tree(w,mode,n,get,raw):
    rows=[p.split() for p in raw.splitlines()];N=len(rows)
    def parse(i):
        assert i<N;cmd,*rest=rows[i];nums=list(map(int,rest))
        if cmd=='B':
            a,b=nums;assert 0<=a<b<n
            left,j,L=parse(i+1);right,k,R=parse(j)
            return (a,b,left,right,L,R),k,L|R
        if cmd=='L':assert len(nums)==1;return nums,i+1,set(nums)
        assert cmd=='M' and len(nums)==4;return nums,i+1,set(nums[:2])
    tree,k,ids=parse(0);assert k==N
    def visit(node,data):
        if isinstance(node,tuple):
            a,b,left,right,L,R=node
            for sub,keys,x,y in [(left,L,a,b),(right,R,b,a)]:
                visit(sub,{k:(d,descend(n,d,v,x,y)) for k in keys for d,v in [data[k]]})
        elif len(node)==1:
            v=data[node[0]][1];assert max(v)<=0 and min(v)<0,(w,mode,node)
        else:
            i,j,d,t=node;assert 0<t<100000 and max(data[i][0],data[j][0])<=d<=12
            a=elevate(n,*data[i],d);b=elevate(n,*data[j],d)
            A=max(map(abs,a));B=max(map(abs,b));assert A and B
            p=[t*x*B+(100000-t)*y*A for x,y in zip(a,b)]
            assert max(p)<=0 and min(p)<0,(w,mode,node)
    visit(tree,{i:get(i) for i in ids});return N
def discovery(mode):
    for f in (W/mode).glob('*.proof'):
        with f.open()as h:
            for head in h:
                w,n=head.split();yield w,''.join(next(h) for i in range(int(n)))
if __name__=='__main__':
    from verify53 import load_supports
    mode=sys.argv[1];rr=list(discovery(mode));ws={w for w,s in rr}
    if not ws:print('Empty');sys.exit()
    A,Q=load_supports(ws,ws if mode!='cone2' else set())
    count=0
    for w,s in rr:count+=replay(w,mode,s,A[w][2],Q.get(w,[]))
    print(mode,len(ws),count)
