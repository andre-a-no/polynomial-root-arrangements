from project57 import *
from strong57 import matrix as strong
from trace56 import system as trace_model,constraints_trace
from model56 import build,constraints
from box55 import boxes,build as compile_box
from checkbox55 import pull
from checkcone55 import run_tree
from tempfile import TemporaryDirectory
import subprocess
@lru_cache(maxsize=6)
def context(w,m):
    t=m.startswith('t');g,pos=layout(w,*parse(m.removeprefix('t')));n,reg,*_=(trace_model if t else build)(g)
    ok=(constraints_trace if t else constraints)(w,g,pos)
    return g,n,reg,ok
def check(w,m,cert):
    ps,raw=cert;A,E=strong(w);checkcuts(w,m,A,E,ps);rows=list(map(cutrow,ps))
    g,n,reg,ok=context(w,m);N=len(reg.data);ls=iter(raw.splitlines());total=0
    for box in boxes(rows,n):
        typ,ct=next(ls).split();assert typ=='T'
        def get(idx):
            if -100000000-n<idx<=-100000000:r=(1,tuple(int(j==-100000000-idx) for j in range(n)))
            elif idx>N:
                assert idx<=N+len(rows);r=1,rows[idx-N-1]
            else:
                assert idx in ok;d,v=reg.data[abs(idx)-1];r=d,v if idx>0 else tuple(-i for i in v)
            return r[0],pull(n,*r,box)
        total+=run_tree(w,m,n,get,'\n'.join(next(ls) for _ in range(int(ct))))
    assert next(ls,None) is None
    return total+1
def job(arg):
    ws,m,d,j,cap=arg;gg={}
    for w in ws:
        g,n,reg,ok=context(w,m);ps=cutproof(w,m,*strong(w));rr=list(map(cutrow,ps));bb=boxes(rr,n)
        arr=[w,len(ok),*sorted(ok),len(rr),*(a for r in rr for a in r),len(bb),*(v for s in bb for x in s for v in x)]
        gg.setdefault(g,[]).append((w,' '.join(map(str,arr)),ps))
    with TemporaryDirectory(dir=d)as sub,(d/f'{m}.{j}.hits').open('w')as writer:
        root=Path(sub)
        for g,items in gg.items():
            n,reg,*_=(trace_model if m.startswith('t') else build)(g)
            a=root/'sys';b=root/'cases';c=root/'out'
            with a.open('w')as f:
                print(n,len(reg.data),file=f)
                for deg,v in reg.data:print(deg,*v,file=f)
            b.write_text('\n'.join(s for _,s,_ in items)+'\n');p={w:ps for w,s,ps in items}
            subprocess.run([WORK/'box',a,b,c,str(cap)],check=True)
            with c.open()as f:
                for head in f:
                    w,num=head.split();raw=''.join(next(f) for i in range(int(num)))
                    print(json.dumps([w,'b'+m,[p[w],raw]],separators=(',',':')),file=writer,flush=True)
def main():
    name,modes,N,cap,workers=sys.argv[1:];ws=ordered()[:int(N)];d=WORK/name;d.mkdir(exist_ok=True)
    from strong57 import inputs
    from regional52 import inherit
    compile_box(WORK)
    cpp=WORK/'box.cpp';cpp.write_text(cpp.read_text().replace('k<=7;k++','k<=8;k++').replace('d<=7;d++','d<=8;d++'))
    subprocess.run(['g++','-O3','-std=c++17',cpp,'-o',WORK/'box'],check=True)
    inputs();inherit()
    jobs=[(ws[i:i+10],m,d,i,int(cap)) for i in range(0,len(ws),10) for m in modes.split(',')]
    with ProcessPoolExecutor(int(workers))as pool:
        for i,_ in enumerate(pool.map(job,jobs)):
            if (i+1)%10==0:print(i+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':modes.split(','),'budget':int(cap)}))
if __name__=='__main__':main()
