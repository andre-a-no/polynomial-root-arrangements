"""Outer supporting halfspaces for root-gap charts, and their homogeneous moment lifts."""
from base57 import *
from support50 import full_rows
from harmonic52 import model
from scipy.optimize._highspy import _core as core
from scipy.spatial import ConvexHull,QhullError
from model56 import layout,parse
from moment56 import makematrix,prove,basis
from couple56 import extend
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from functools import lru_cache
import numpy as np,math
K=65536
D=2**24
@lru_cache(maxsize=128)
def matrices57(w):return full_rows(w)
def geometry(w,mode):
    g,pos=layout(w,*parse(mode.removeprefix('t')));n=sum(len(indices) for _,indices in g)-1
    marks=pos[:n+1];idx=np.arange(27);Z=np.array([(a<=idx)&(idx<b) for a,b in zip(marks,marks[1:])],dtype=np.int64)
    inside=w[marks[0]:marks[-1]+1]
    # The centroid lies in the span, and n-1 roots of at least one layer are in it.
    assert '6' in inside or any(inside.count(str(d))==7-d for d in range(6))
    assert any(inside.count(str(d))>=6-d for d in range(6))
    return Z
def cutproof(w,mode,A,E,full=True):
    Z=geometry(w,mode);n=len(Z);h=Z.sum(0);M=np.vstack((A,E));opt=model(np.vstack((M,h)),len(A))
    ix=np.arange(27,dtype=np.int32);mx=int(np.abs(M).max());seen=set();points=[];proofs=[]
    def add(dr):
        dr=np.array(dr,dtype=np.int64);dr-=min(dr);div=math.gcd(*map(int,dr))
        if not div:return
        dr//=div;key=tuple(map(int,dr))
        if key in seen:return
        seen.add(key);obj=dr@Z;opt.changeColsCost(27,ix,obj.astype(float));opt.run()
        if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:return
        sol=opt.getSolution();points.append(Z@np.array(sol.col_value));y=np.array(sol.row_dual)
        if not np.all(np.isfinite(y)) or np.max(abs(y))>1.e7:return
        y[:len(A)]=np.maximum(y[:len(A)],0);cw=np.rint(D*y).astype(np.int64);ids=np.flatnonzero(cw[:-1]);off=int(cw[-1])
        if mx*sum(abs(int(cw[j])) for j in ids)+abs(off)+int(max(dr))*D>=2**61:return
        res=D*obj-off*h
        if len(ids):res-=cw[ids]@M[ids]
        value=K*(off+12*min(0,int(res.min())))//D
        if value>0:proofs.append([list(key),value,off,[[int(j),int(cw[j])] for j in ids]])
    for i in range(n):
        vi=np.eye(n,dtype=int)[i]
        add(vi);add(-vi)
        for j in range(i):
            v=vi-np.eye(n,dtype=int)[j];add(v);add(-v)
    if full:
        for amp in (16,96):
            pts=np.unique(np.round(np.array(points)[:,:-1],10),axis=0)
            try:hull=ConvexHull(pts)
            except QhullError:break
            directions=set()
            for e in hull.equations:
                a=np.r_[-e[:-1],0];a/=max(abs(a));directions.add(tuple(np.rint(a*amp).astype(int)))
            for dr in sorted(directions)[:48]:add(dr)
    return proofs
def cutrow(p):
    dr,val,off,coeffs=p;r=[K*x-val for x in dr];s=math.gcd(*r);return tuple(x//s for x in r)
def checkcuts(w,mode,A,E,proofs):
    Z=geometry(w,mode).astype(object);h=Z.sum(0);M=np.vstack((A,E)).astype(object)
    for dr,val,off,cw in proofs:
        assert len(dr)==len(Z) and len({j for j,k in cw})==len(cw)
        res=D*(np.array(dr,dtype=object)@Z)-off*h
        for j,k in cw:
            assert 0<=j<len(M) and type(k)==int and (j>=len(A) or k>=0)
            res-=k*M[j]
        assert val<=K*(off+12*min(0,min(res)))//D
def checkdual(rows,proof):
    lookup=dict(zip(rows.labels,range(len(rows.rows))));t=[0]*rows.n;strict=False;seen=set()
    for *tag,c in proof:
        key=tuple(tag);assert type(c)==int and c>0 and key not in seen;seen.add(key);i=lookup[key]
        for j,k in zip(*rows.rows[i]):t[j]+=int(k)*c
        strict|=rows.diag[i][1]
    assert max(t)<=0 and (min(t)<0 or strict)
    return len(proof)
def runword(w,mode,degree):
    A,E=matrices57(w);P=cutproof(w,mode,A,E);rows=makematrix(w,mode,degree,(A,E));lookup={}
    for p in P:
        c=cutrow(p)
        if c in lookup:continue
        lookup[c]=p;extend(rows,len(c),degree,c)
    dual=prove(rows)
    if dual:
        needed={tuple(t[1:-2]) for t in dual if t[0]=='c'}
        return [degree,[lookup[c] for c in sorted(needed)],dual]
def verify(w,mode,p):
    deg,cuts,dual=p;assert 1<=deg<=12
    A,E=matrices57(w);checkcuts(w,mode,A,E,cuts);rows=makematrix(w,mode,deg,(A,E))
    for c in map(cutrow,cuts):extend(rows,len(c),deg,c)
    return checkdual(rows,dual)
def ordered():
    fam={r['tail'] for r in csv.DictReader((PARENT/'results/derivative_families.tsv').open(),delimiter='\t') if r['status56']=='unresolved'}
    return sorted(pending(),key=lambda w:(not any(signature(z)[0] in fam for z in [w,w[::-1]]),hashlib.sha256(('proj57'+w).encode()).digest()))
def batch(arg):
    ws,mode,d,j=arg
    with (d/f'{mode}.{j}.hits').open('w') as f:
        for w in ws:
            p=runword(w,mode,6)
            if p:print(json.dumps([w,'p'+mode,p],separators=(',',':')),file=f,flush=True)
def main():
    name,modes,N,workers=sys.argv[1:];ws=ordered()[:int(N)];d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(ws[i:i+15],m,d,i) for i in range(0,len(ws),15) for m in modes.split(',')]
    with ProcessPoolExecutor(int(workers)) as pool:
        for j,_ in enumerate(pool.map(batch,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':modes.split(','),'degree':6}))
if __name__=='__main__':main()
