"""Re-use certified linear constraints on the reflected vector of 27 successive gaps."""
from base64_stage import *
from contextlib import contextmanager
import strong57,marked57
from grid60 import grid
@contextmanager
def reflected(w):
    v=w[::-1];assert w<v
    a,e=strong57.matrix(w);old=strong57.BOX.get(v);strong57.BOX[v]=(a[:,::-1].copy(),e[:,::-1].copy())
    try:yield v
    finally:
        if old is None:strong57.BOX.pop(v)
        else:strong57.BOX[v]=old
def search(w,m,q,depth,rounds,sub):
    with reflected(w) as v:
        if m=='G':
            with grid(q):t=marked57.run(v,depth,rounds,sub)
            pr=[q,t] if t else None
        else:
            import rank62,tangent63,combo64
            pr={'T':tangent63,'R':rank62,'J':combo64}[m].search(v,q,depth,rounds,sub)
        if pr:return [m,pr]
def replay(w,p):
    m,pr=p
    with reflected(w) as v:
        if m=='J':
            from combo64 import replay as check
            return check(v,pr)
        from audit63 import check_one
        return check_one([v,m,pr])
