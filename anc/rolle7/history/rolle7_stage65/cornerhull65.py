"""Simultaneous Viète constraints from the convex hull of all corners of each root box."""
from base65 import *
from contextlib import contextmanager
from itertools import product
from math import comb
import root57 as root, marked57 as marked, rank62
import numpy as np
from scipy.sparse import csr_matrix
def coefficients(v):
    c=[1]
    for x in v:c=[a-x*b for a,b in zip(c+[0],[0]+c)]
    return c
class Hull:
    def __init__(self,w,base,l,h,q):
        self.base=base;self.groups=[];self.extra=[];self.q=q
        for n in range(3,8):
            ix=root.roots(w,n)
            vv=list(product(*[tuple(dict.fromkeys((l[i],h[i]))) for i in ix]))
            start=sum(self.groups);self.groups.append(len(vv))
            cc=[coefficients(v) for v in vv]
            items=[(i,q,0,[v[j] for v in vv]) for j,i in enumerate(ix)]
            for j in range(1,n+1):
                scale=comb(n,j)*q**j
                scope=28+j-3 if j>=3 else -1
                items.append((scope,scale*root.B[j-3] if j>=3 else 0,-scale if j==2 else 0,[c[j] for c in cc]))
            for col,k,c,vs in items:
                d=max(abs(k),abs(c),max(map(abs,vs)),1)
                self.extra.append((col,k,c,start,vs,d))
    def solver(self):
        opt=self.base.solver();N=sum(self.groups);empty=np.array([],np.int32)
        opt.addCols(N,np.zeros(N),np.zeros(N),np.ones(N),0,np.zeros(N+1,np.int32),empty,np.zeros(0))
        dim=34+N;rows=[];lo=[];hi=[]
        for col,k,c,start,vs,d in self.extra:
            for s in (1,-1):
                r=np.zeros(dim);r[33]=1.
                if col>=0:r[col]=s*k/d
                r[34+start:34+start+len(vs)]=[-s*x/d for x in vs]
                rows.append(r);lo.append(-s*c/d);hi.append(1e30)
        st=34
        for count in self.groups:
            r=np.zeros(dim);r[st:st+count]=1;st+=count;rows.append(r);lo.append(1.);hi.append(1.)
        m=csr_matrix(np.array(rows));opt.addRows(len(rows),np.array(lo),np.array(hi),m.nnz,m.indptr,m.indices,m.data)
        return opt
    def exact(self,cost,pr):
        z=[v*root.UNIT for v in cost];residual=[0]*sum(self.groups);seen=set()
        L=len(self.base.rows);N=2*len(self.extra)
        for i,mu in pr:
            assert type(i)==type(mu)==int and 0<=i<L+N+len(self.groups) and i not in seen and mu>0;seen.add(i)
            if i<L:
                r=self.base.rows[i];scale=mu*root.UNIT//(self.base.maxima[i]*root.MULT)
                for j,v in enumerate(r):z[j]-=scale*v
            elif i<L+N:
                col,k,c,start,vs,d=self.extra[(i-L)//2]
                scale=mu*root.UNIT//(d*root.MULT)
                if (i-L)%2:scale=-scale
                if col>=0:z[col]-=scale*k
                z[-1]-=scale*c
                for j,v in enumerate(vs):residual[start+j]+=scale*v
        lo,hi=self.base.box;ans=z[-1]+sum(v*(a if v>=0 else b) for v,a,b in zip(z[:-1],lo,hi))
        start=0
        for count in self.groups:ans+=min(residual[start:start+count]);start+=count
        return ans
@contextmanager
def enhanced(q):
    with rank62.enhanced(q):
        old=marked.model57
        def model(w,l,h,use):return Hull(w,old(w,l,h,use),l,h,q)
        marked.model57=model
        try:yield
        finally:marked.model57=old
def search(w,q,depth,rounds,sub):
    with enhanced(q):
        tree=marked.run(w,depth,rounds,sub)
        if tree:return [q,tree]
def replay(w,p):
    q,t=p
    with enhanced(q):return marked.replay(w,t)
