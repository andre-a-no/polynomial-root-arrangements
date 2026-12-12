"""Generate and independently replay integer intervals with exact predecessor support rows."""
from base61 import *
from polar61 import grid,initial,iterate,model,root,mk
import subprocess
from functools import lru_cache

XQ=512
CQ=1<<22
@lru_cache(maxsize=1)
def binary():
    folder=tempfile.TemporaryDirectory();exe=Path(folder.name)/'box'
    subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'box61.cpp'),'-o',exe],check=True)
    return folder,exe
def render(w,l,h):
    rows=mk.begin(w);text=[w]
    for i,(a,b) in enumerate(zip(l,h)):
        scale=1 if i<28 else CQ//XQ
        text.append(f'{scale*a} {scale*b}')
    text.append(str(len(rows)))
    for r in rows:
        terms=[(i,x) for i,x in enumerate(r[:-1]) if x]
        assert all(abs(v)<2**49 for i,v in terms) and abs(r[-1])<2**62
        text.append(' '.join(map(str,[len(terms),r[-1],*(v for term in terms for v in term)])))
    return '\n'.join(text)+'\n'
def solve(w,rounds,budget,exe):
    with grid(XQ):
        l,h=initial(w,XQ);history=[]
        for j in range(rounds):
            use=bool(j);tag,steps=iterate(w,l,h,XQ,use)
            if tag=='finish':return 'P',[XQ,[history,['F',use,steps]]]
            if tag!='step' or not steps:break
            history.append([use,steps]);mk.upd(l,h,steps)
            if any(a>b for a,b in zip(l,h)):return 'P',[XQ,[history,['E']]]
        with tempfile.TemporaryDirectory()as d:
            inp=Path(d)/'data';out=Path(d)/'tree';inp.write_text(render(w,l,h))
            subprocess.run([exe,inp,str(budget),out],check=True,timeout=85)
            if out.exists():return 'B',[history,out.read_text()]
def replay(w,p):
    history,tree=p;count=0
    with grid(XQ):
        l,h=initial(w,XQ)
        for use,steps in history:
            data=model(w,l,h,XQ,use)
            for i,s,bound,du in steps:
                assert type(i)==int and type(bound)==int and 0<=i<33 and s in (-1,1)
                cost=root.var(i);cost[i]=s;assert bound<=XQ*data.exact(cost,du)//root.UNIT;count+=1
            mk.upd(l,h,steps)
        with tempfile.TemporaryDirectory()as d:
            inp=Path(d)/'data';out=Path(d)/'tree';inp.write_text(render(w,l,h));out.write_text(tree)
            n=int(subprocess.check_output([binary()[1],inp,'check',out]));assert n==len(tree.splitlines())
    return n+count
