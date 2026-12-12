"""Interval exclusion of a specified equality in the closure of a strict root word."""
from contextlib import contextmanager
import marked57
from grid60 import grid
import root57

@contextmanager
def enhanced(q,i,j,anchor=False):
    with grid(q):
        old=marked57.model57
        row=[0]*34;row[i]=1;row[j]=-1
        oldinitial=marked57.initial
        def value(w):
            h=i if w[i] in "56" else j
            assert w[h] in "56" and j==i+1
            return 0 if w[h]=="6" else (-q if h==w.index("5") else q)
        def initial(w):
            l,u=oldinitial(w)
            l[i]=l[j]=u[i]=u[j]=value(w)
            return l,u
        def model(w,lo,hi,use):
            rows=[tuple(row)]
            if anchor:
                d=int(w[j] if w[i] in "56" else w[i])
                a=root57.norm(root57.val(7-d,value(w)))
                rows.extend((a,tuple(-v for v in a)))
            return root57.Data(w,old(w,lo,hi,use).rows+rows)
        marked57.model57=model
        if anchor:marked57.initial=initial
        try:yield
        finally:
            marked57.model57=old
            marked57.initial=oldinitial

def search(w,i,j,q=1024,depth=2,rounds=4,sub=2):
    with enhanced(q,i,j):
        tree=marked57.run(w,depth,rounds,sub)
        if tree:return [q,tree]

def anchor_search(w,i,j):
    q=1024
    with enhanced(q,i,j,True):
        t=marked57.run(w,2,4,2)
        if t:return [q,"anchor",t]

def replay(w,i,j,p):
    assert isinstance(p,list) and len(p) in (2,3)
    if len(p)==3 and p[1]=="slab":
        assert p[0]==1024 and 0<=i<j<28
        with slab(p[0],i,j):return marked57.replay(w,p[2])
    anchor=len(p)==3
    if anchor:assert p[1]=="anchor" and (w[i] in "56" or w[j] in "56") and j==i+1
    q,t=p[0],p[-1]
    assert q==1024 and 0<=i<j<28
    with enhanced(q,i,j,anchor):return marked57.replay(w,t)

def vertical(w,g,full):
    """List possible exit walls and adjacent retained chambers for a vertical translate."""
    assert g in (-1,1)
    sign=-1;events=[]
    for i,c in enumerate(w):
        if c=='0':
            sign=-sign
        elif sign*g<0:
            if c=='1':
                if 0<i<27 and w[i-1:i+2]=='010':
                    events.append((i-1,i+1,None))
            else:
                for j in (i-1,i+1):
                    if 0<=j<28 and w[j]=='0':
                        a,b=sorted((i,j))
                        v=w[:a]+w[b]+w[a]+w[b+1:]
                        if v in full:events.append((a,b,v))
    return events

def walls(records):
    """The same collision is forbidden in either orientation and from either side."""
    out=set()
    for w,i,j in records:
        for v,a,b in ((w,i,j),(w[::-1],27-j,27-i)):
            out.add((v,a,b))
            if b==a+1 and abs(int(v[a])-int(v[b]))>=2:
                other=v[:a]+v[b]+v[a]+v[b+1:]
                out.add((other,a,b))
    return out

def graph(w,g,known,full,blocked):
    from collections import deque
    assert w in full and not known.intersection({w})
    todo=deque([w]);seen={w}
    while todo:
        v=todo.popleft()
        for i,j,neighbor in vertical(v,g,full):
            if (v,i,j) in blocked:continue
            if neighbor is None or neighbor in known:return 0
            if neighbor not in seen:
                seen.add(neighbor);todo.append(neighbor)
    return len(seen)

def generic():
    """Critical and higher-derivative marker values are generically all different."""
    from math import prod
    import sympy as sp
    x,y=sp.symbols('x y');prime=1009
    p=prod(x-a for a in (-11,-6,-2,1,3,7,10)).expand()
    res=sp.Poly(1,y,modulus=prime)
    for d in range(1,7):
        r=sp.resultant(sp.diff(p,x,d),y-p,x)
        res*=sp.Poly(r,y,modulus=prime)
    assert res.degree()==21 and res.gcd(res.diff()).degree()==0
    return res.degree()

@contextmanager
def slab(q,i,j):
    """Use the strict-word model on a positive-width strip near the contact."""
    import rank62
    with rank62.enhanced(q):
        old=marked57.model57;oldinitial=marked57.initial
        row=[0]*34;row[i]=q;row[j]=-q;row[-1]=1
        def initial(w):
            l,u=oldinitial(w)
            l[i]=max(l[i],l[j]-1);u[j]=min(u[j],u[i]+1)
            return l,u
        def model(w,lo,hi,use):
            return root57.Data(w,old(w,lo,hi,use).rows+[tuple(row)])
        marked57.initial=initial;marked57.model57=model
        try:yield
        finally:
            marked57.model57=old;marked57.initial=oldinitial

def slab_search(w,i,j):
    q=1024
    with slab(q,i,j):
        tree=marked57.run(w,2,4,2)
        if tree:return [q,"slab",tree]
