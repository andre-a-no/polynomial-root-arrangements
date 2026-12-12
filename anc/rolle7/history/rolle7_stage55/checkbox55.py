"""Exact simplex pullback (polar form) for a projected box."""
from checkcone55 import inputs,run_tree,basis
from box55 import boxes
from project55 import check,positions
from mixed55 import cuts,spec
from shape_bounds50 import vectors
from itertools import combinations_with_replacement
from functools import lru_cache

def pull(n,d,v,vertices):
    @lru_cache(None)
    def row(path):
        if not path:return v
        previous=row(path[:-1]);vertex=vertices[path[-1]]
        degree=d-len(path);out=[];slots=basis(n,degree+1)[1]
        for e in basis(n,degree)[0]:
            total=0
            for i,c in enumerate(vertex):
                if c:
                    t=list(e);t[i]+=1;total+=c*previous[slots[tuple(t)]]
            out.append(total)
        return tuple(out)
    return tuple(row(p)[0] for p in combinations_with_replacement(range(n),d))
def replay(w,mode,raw,A,E,s,q,proofs):
    extra=check(w,mode,A,E,proofs)
    if mode=='cone2':rows=[tuple(65536*i-b for i in a) for a,b in zip(vectors(),s) if b>min(a)*65536]
    else:rows=cuts(w,*spec(mode),s,q)
    dim,get=inputs(w,mode,s,q,extra);order=boxes(rows+extra,dim);lines=iter(raw.splitlines());total=0
    for box in order:
        kind,count=next(lines).split();assert kind=='T';length=int(count)
        def physical(idx):
            if -100000000-dim<idx<=-100000000:
                d,v=1,tuple(int(j==-100000000-idx) for j in range(dim))
            else:d,v=get(idx)
            return d,pull(dim,d,v,box)
        total+=run_tree(w,mode,dim,physical,'\n'.join(next(lines) for _ in range(length)))
    assert next(lines,None) is None
    return total
