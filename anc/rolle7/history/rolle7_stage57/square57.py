"""Nonnegative squares and quadratic-root comparisons in one gap-moment system."""
from project57 import *
from strong57 import matrix
from focus56 import probe
from trace56 import system as sys_t,constraints_trace
from model56 import Registry
from algebraic56 import system_a,context as alg_context,candidates,difference
from math import factorial,prod
from itertools import combinations_with_replacement
@lru_cache(maxsize=256)
def polynomials(w,m,D):
    g,pos=layout(w,*parse(m.removeprefix('t')));reg=system_a(g)[1];plain,sg=alg_context(w,g,pos);n=len(geometry(w,m));out={}
    for i in plain:
        d,v=reg.data[abs(i)-1];out[('a',i)]=(d,v if i>0 else tuple(-x for x in v))
    for l,h in candidates(g,sg):
        R=Registry(n);key=R.add(difference(g,l,h),6)
        if key:out[('j',l,h)]=R.data[0]
    return out
def getpoly(w,m,tag):
    g,pos=layout(w,*parse(m.removeprefix('t')));reg=system_a(g)[1];plain,s=alg_context(w,g,pos);n=len(geometry(w,m))
    if tag[0]=='a':
        _,i=tag;assert i in plain;d,v=reg.data[abs(i)-1];return d,v if i>0 else tuple(-x for x in v)
    _,l,h=tag;assert tag[0]=='j' and 0<=l<len(s) and 0<=h<len(s) and s[l]<0<s[h]
    R=Registry(n);k=R.add(difference(g,l,h),6);assert k==1;return R.data[0]
def mono(n,d,v):
    exp=basis(n,d)[0]
    coeff=[a*factorial(d)//prod(factorial(i) for i in e) for a,e in zip(v,exp)]
    den=math.gcd(*coeff);return tuple(t//den for t in coeff)
def lift(rows,n,D,tag,pol):
    d,b=pol
    if d>D:return
    v=mono(n,d,b)
    if min(v)>=0:return
    ex,slot=basis(n,d)[0],basis(n,D)[1]
    sel=[(e,k) for e,k in zip(ex,v) if k]
    for j,f in enumerate(basis(n,D-d)[0]):
        ids=[slot[tuple(t+u for t,u in zip(e,f))] for e,k in sel]
        rows.add(('extra',*tag,j),ids,[k for e,k in sel],True)
def proj(w,m,D):
    A,E=matrix(w);rows=makematrix(w,m,D,(A,E));Z=geometry(w,m);n=len(Z)
    cuts=set()
    for a in A:
        cut=a[np.argmax(Z,axis=1)]
        if (cut@Z==a).all() and min(cut)<0:cuts.add(tuple(map(int,cut)))
    # Map the necessary P''-shape cuts through affine recovered roots as well.
    from model56 import primitives
    g,pos=layout(w,*parse(m.removeprefix('t')));_,_,X,known,_=primitives(g)
    if len(known.get(2,[]))==5:
        sites=sorted(known[2],key=lambda j:pos[j]);u=[tuple(int(i==j) for j in range(n)) for i in range(n)]
        T=np.array([[X[y].get(e,0)-X[x].get(e,0) for e in u] for x,y in zip(sites,sites[1:])]);ix=np.arange(27);indices=sorted(pos[j] for j in sites)
        V=np.array([(ix>=x)&(ix<y) for x,y in zip(indices,indices[1:])],dtype=np.int64)
        for a in A:
            q=a[np.argmax(V,axis=1)]
            if (q@V==a).all():
                c=q@T;div=math.gcd(*map(int,c))
                if div and min(c)<0:cuts.add(tuple(int(i)//div for i in c))
    for c in sorted(cuts):extend(rows,n,D,c)
    return rows,n
@lru_cache(maxsize=None)
def square_idx(n,D):
    m=D//2;ex=basis(n,m)[0];sl=basis(n,D)[1]
    return np.array([[sl[tuple(i+j for i,j in zip(e,f))] for e in ex] for f in ex],dtype=int)
def append_square(rows,idx,c):
    v={}
    for i,k in enumerate(c):
        if k:
            for j in range(i+1):
                if c[j]:
                    a=int(idx[i,j]);v[a]=v.get(a,0)+k*c[j]*(1 if i==j else 2)
    v={j:k for j,k in v.items() if k};rows.add(('sq',*c),list(v),list(v.values()),False)
def seek(w,m,D,rounds):
    rows,n=proj(w,m,D)
    for tag,p in polynomials(w,m,D).items():lift(rows,n,D,tag,p)
    idx=square_idx(n,D);seen=set()
    for j in range(rounds+1):
        dual,z=probe(rows)
        if dual:return [D,dual]
        if z is None or j==rounds:return
        M=z[idx];s=np.sqrt(np.maximum(np.diag(M),1.e-40));table=M/s[:,None]/s
        eig,U=np.linalg.eigh(table);new=0
        for i,k in enumerate(eig[:6]):
            if k>=-1.e-7:continue
            u=U[:,i]/s;u/=abs(u).max()
            for den in [3,20,150,1024]:
                v=np.rint(u*den).astype(int);c=tuple(map(int,v))
                if c not in seen and v@M@v< -1.e-7:
                    seen.add(c);append_square(rows,idx,c);new+=1
        if not new:return
def verify(w,m,p):
    D,proof=p;assert D in (6,8,10)
    rows,n=proj(w,m,D);idx=square_idx(n,D)
    sqs=set();extras=set()
    for *tag,c in proof:
        if tag[0]=='sq':sqs.add(tuple(tag[1:]))
        if tag[0]=='extra':extras.add(tuple(tag[1:-1]))
    for tag in extras:lift(rows,n,D,tag,getpoly(w,m,tag))
    for s in sqs:
        assert len(s)==len(idx) and all(type(k)==int for k in s);append_square(rows,idx,s)
    return checkdual(rows,proof)
def job(args):
    j,ws,m,D,rounds,d=args
    with (d/f'{m}.{j}.hits').open('w')as f:
        for w in ws:
            pr=seek(w,m,D,rounds)
            if pr:print(json.dumps([w,'s'+m,pr],separators=(',',':')),file=f,flush=True)
def main():
    name,N,modes,D,rounds,workers=sys.argv[1:];ws=sorted(pending(),key=lambda w:hashlib.sha256(('square57'+w).encode()).digest())[:int(N)]
    from strong57 import inputs
    from regional52 import inherit
    inputs();inherit();d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(i,ws[i:i+4],m,int(D),int(rounds),d) for i in range(0,len(ws),4) for m in modes.split(',')]
    with ProcessPoolExecutor(int(workers)) as pool:
        for j,_ in enumerate(pool.map(job,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':modes.split(','),'degree':int(D),'cut_rounds':int(rounds)}))
if __name__=='__main__':main()
