"""Branch simultaneously on abscissae and normalized coefficients using Bernstein enclosures."""
from base66 import *
import marked57 as md,root57 as rt,rank62
from math import comb
from functools import lru_cache
import numpy as np
from scipy.optimize._highspy import _core as core
B=(1,0,-1,*rt.B)
@lru_cache(12000)
def bern(n,a,b,q):
    # q^n times the degree-n blossom, entry j multiplies the normalized coefficient z_j.
    return [[q**j*B[j]*sum(comb(m,h)*comb(n-m,n-j-h)*b**h*a**(n-j-h) for h in range(max(0,n-j-(n-m)),min(n-j,m)+1)) for j in range(n+1)] for m in range(n+1)]
def rows(w,l,h,q):
    lo=[q,0,q,*l[28:]];hi=[q,0,q,*h[28:]];out=[]
    for i,c in enumerate(w):
        a,b=l[i],h[i]
        for n in range(3,8):
            left=sum(d==str(7-n) for d in w[:i]);sign=0 if c==str(7-n) else (-1)**(n-left)
            bs=bern(n,a,b,q)
            for t in sorted({a,(a+b)//2,b}):
                grad=[comb(n,j)*B[j]*q**j*t**(n-j) for j in range(n+1)]
                slope=sum(comb(n,j)*(n-j)*B[j]*q**j*t**(n-j-1)*(lo[j]+hi[j]) for j in range(n))//(2*q)
                lower=None;upper=None
                # Bound n*q times the error F - slope*x - sum(grad[j]*z_j).
                for m,br in enumerate(bs):
                    low=high=-q*slope*((n-m)*a+m*b)
                    for j,v in enumerate(br):
                        e=n*(v-(grad[j] if j>=3 else 0))
                        low+=e*(lo[j] if e>=0 else hi[j]);high+=e*(hi[j] if e>=0 else lo[j])
                    lower=low if lower is None else min(lower,low);upper=high if upper is None else max(upper,high)
                # The actual coordinate is X=x/q, so the variable term is slope*q*X.
                row=[0]*34;row[i]=slope*n*q*q
                for j in range(3,n+1):row[28+j-3]=grad[j]*n*q
                if sign>=0:
                    row[-1]=upper;out.append(rt.norm(row))
                if sign<=0:
                    row[-1]=lower;out.append(rt.norm([-x for x in row]))
    return out
def model(w,l,h,use,q):
    if any(a>b for a,b in zip(l,h)):raise ValueError('inverted box')
    base=md.model57(w,l[:28],h[:28],use)
    more=[]
    for i in range(28,33):
        a=[0]*34;a[i]=q;a[-1]=-l[i];more.append(tuple(a))
        a=[0]*34;a[i]=-q;a[-1]=h[i];more.append(tuple(a))
    return rt.Data(w,base.rows+more+rows(w,l,h,q))
def iteration(w,l,h,use,q):
    data=model(w,l,h,use,q);lp=data.solver();lp.run()
    if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:return 'STOP',None
    if lp.getObjectiveValue()>1e-10:
        f=rt.dual(lp)
        if data.exact([0]*34,f)>0:return 'F',f
        return 'STOP',None
    lp.changeColBounds(33,0.,0.);steps=[];ix=np.arange(34,dtype=np.int32)
    for i in range(33):
        if l[i]==h[i]:continue
        for sign in (1,-1):
            v=np.zeros(34);v[i]=sign;lp.changeColsCost(34,ix,v);lp.run()
            if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            old=l[i] if sign>0 else -h[i]
            if lp.getObjectiveValue()*q<old+.99999:continue
            ds=rt.dual(lp);c=rt.var(i);c[i]=sign;val=q*data.exact(c,ds)//rt.UNIT
            if val>old:steps.append([i,sign,val,ds])
    return 'step',steps
def initial(w,q):
    l,h=md.initial(w);return l+[-q]*5,h+[q]*5
def search(w,q=1024,depth=4,rounds=5,sub=3):
    with rank62.enhanced(q):
        def visit(l,h,d,first):
            history=[]
            for it in range(rounds if first else sub):
                use=not first or it!=0;s,p=iteration(w,l,h,use,q)
                if s=='F':return [history,['F',use,p]]
                if s=='STOP':return
                if not p:break
                history.append([use,p]);md.upd(l,h,p)
                if any(a>b for a,b in zip(l,h)):return [history,['E']]
            if d==0:return
            i,t=md.choose(w,l[:28],h[:28])
            if d%3==0:
                u=max(range(28,33),key=lambda j:(h[j]-l[j])*(1 if j<=30 else .75))
                if 2*(h[u]-l[u])>h[i]-l[i]:i=u;t=(l[u]+h[u])//2
            if not l[i]<t<h[i]:return
            hl=h.copy();hl[i]=t;left=visit(l.copy(),hl,d-1,False)
            if left:
                lr=l.copy();lr[i]=t;right=visit(lr,h.copy(),d-1,False)
                if right:return [history,['B',i,t,left,right]]
        tree=visit(*initial(w,q),depth,True)
        if tree:return [q,tree]
def replay(w,p):
    q,tree=p
    with rank62.enhanced(q):
        def visit(l,h,node):
            hist,last=node;count=1
            for use,steps in hist:
                data=model(w,l,h,use,q)
                for i,sg,v,ds in steps:
                    assert 0<=i<33 and sg in (-1,1);c=rt.var(i);c[i]=sg
                    assert v<=q*data.exact(c,ds)//rt.UNIT;count+=1
                md.upd(l,h,steps)
            if last[0]=='E':assert any(a>b for a,b in zip(l,h))
            elif last[0]=='F':assert model(w,l,h,last[1],q).exact([0]*34,last[2])>0
            else:
                tag,i,t,a,b=last;assert tag=='B' and 0<=i<33 and l[i]<t<h[i]
                hl=h.copy();hl[i]=t;count+=visit(l.copy(),hl,a)
                lr=l.copy();lr[i]=t;count+=visit(lr,h.copy(),b)
            return count
        return visit(*initial(w,q),tree)
