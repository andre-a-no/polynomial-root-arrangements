"""Feed exact polar-model separation bounds into the inherited all-pair interval verifier."""
from base61 import *
import polar61 as polar,root57 as root,marked57 as mk,fused57 as fused
from implicit57 import Q as DIST,render,verifier
from contextlib import contextmanager
import subprocess

@contextmanager
def grid_model(q):
    old=fused.model57;oldq=fused.GRID
    with polar.grid(q):
        fused.GRID=q;fused.model57=lambda w,l,h,use:polar.model(w,l,h,q,use)
        try:yield
        finally:fused.GRID=oldq;fused.model57=old

def seek(w,q=1024,rounds=9,nodes=20000):
    with grid_model(q):
        l,h=polar.initial(w,q);hist=[]
        for j in range(rounds):
            use=bool(j);tag,steps=polar.iterate(w,l,h,q,use)
            if tag=='finish':return 'P',[q,[hist,['F',use,steps]]]
            if tag!='step' or not steps:break
            hist.append([use,steps]);mk.upd(l,h,steps)
            if any(a>b for a,b in zip(l,h)):return 'P',[q,[hist,['E']]]
        tag=fused.cred(w,l,h)
        if not tag:return
        if tag[0]=='F':return 'P',[q,[hist,tag]]
        cuts=tag[1];b=fused.initialbox(l,h);fused.apply_bounds(b,cuts)
        with tempfile.TemporaryDirectory() as d:
            inp=Path(d)/'data';tree=Path(d)/'tree';inp.write_text(render(w,b))
            subprocess.run([verifier()[1],inp,str(nodes),tree],check=True,timeout=140)
            if tree.is_file():return 'D',[q,hist,cuts,tree.read_text()]

def replay(w,p):
    q,hist,cuts,tree=p;count=0
    with grid_model(q):
        l,h=polar.initial(w,q)
        for use,steps in hist:
            data=polar.model(w,l,h,q,use)
            for i,sg,v,du in steps:
                assert type(i)==int and type(v)==int and 0<=i<33 and sg in (-1,1)
                cost=root.var(i);cost[i]=sg;assert v<=data.exact(cost,du)*q//root.UNIT;count+=1
            mk.upd(l,h,steps)
        data=polar.model(w,l,h,q,True)
        for a,b,sg,v,du in cuts:
            assert 0<=a<b<28 and sg in (-1,1)
            c=[0]*34;c[a]=-sg;c[b]=sg;assert v<=data.exact(c,du)*DIST//(12*root.UNIT);count+=1
        matrix=fused.initialbox(l,h);fused.apply_bounds(matrix,cuts)
        with tempfile.TemporaryDirectory() as d:
            inp=Path(d)/'data';out=Path(d)/'tree';inp.write_text(render(w,matrix));out.write_text(tree)
            n=int(subprocess.check_output([verifier()[1],inp,'check',out]));assert n==len(tree.splitlines())
        return count+n
