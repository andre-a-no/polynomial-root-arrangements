"""Combine certified 33-variable root brackets with the projective interval tree."""
from base63 import *
from grid60 import grid
import cone63,bridge63,root57 as root,marked57 as marked,moments60,polar61 as polar
import numpy as np
from contextlib import contextmanager
Q=512
def model(w,l,h,q,use):
    rows=marked.begin(w)+marked.restrict(w,l,h)
    if use:rows+=root.envelopes(w,l[:28],h[:28])+marked.sections(w,l[:28],h[:28])
    rows+=moments60.constraints(w,l,h)
    return root.Data(w,rows)
@contextmanager
def enhanced():
    original=polar.model;polar.model=model
    try:
        with grid(Q):yield
    finally:polar.model=original
def reduced(w,rows):
    maxima=[6-int(c) for c in w]+[1]*5;result=[]
    for row in rows:
        den=1<<max(0,max(abs(int(v)) for v in row).bit_length()-34)
        v=[(int(a)+den//2)//den for a in row[:-1]]
        slack=sum(abs(int(a)-b*den)*m for a,b,m in zip(row,v,maxima));v.append(-((-int(row[-1])-slack)//den))
        if any(v[:-1]):result.append(root.norm(v))
    return list(dict.fromkeys(result))
def render(w,l,h):
    rows=reduced(w,model(w,l,h,Q,True).rows)
    # The exact auxiliary rows are only needed once the initial boxes have been derived.
    raw=cone63.render(w,[])+'33\n'
    for i,(a,b) in enumerate(zip(l,h)):
        s=1 if i<28 else 8192;raw+=f'{s*a} {s*b}\n'
    return raw+str(len(rows))+'\n'+''.join(' '.join(map(str,row))+'\n' for row in rows)
def search(w,nodes=70,rounds=5):
    with enhanced():
        lo,hi=polar.initial(w,Q);history=[]
        for j in range(rounds):
            use=bool(j);tag,steps=polar.iterate(w,lo,hi,Q,use)
            if tag=='finish':return [history,['F',use,steps]]
            if tag!='step' or not steps:break
            history.append([use,steps]);marked.upd(lo,hi,steps)
            if any(a>b for a,b in zip(lo,hi)):return [history,['E']]
        raw=render(w,lo,hi)
    with bridge63.enhanced():pr=cone63.native(w,raw,nodes)
    if pr:return [history,['B',pr]]
def replay(w,p):
    hist,last=p;ct=0
    with enhanced():
        l,h=polar.initial(w,Q)
        for use,steps in hist:
            data=model(w,l,h,Q,use)
            for i,sg,v,du in steps:
                assert type(i)==type(v)==int and 0<=i<33 and sg in (-1,1)
                cost=root.var(i);cost[i]=sg;assert v<=Q*data.exact(cost,du)//root.UNIT;ct+=1
            marked.upd(l,h,steps)
        if last[0]=='F':assert model(w,l,h,Q,last[1]).exact([0]*34,last[2])>0;return ct+1
        if last[0]=='E':assert any(a>b for a,b in zip(l,h));return ct+1
        assert last[0]=='B';raw=render(w,l,h)
    with bridge63.enhanced():return ct+cone63.native(w,raw,'check',last[1])
