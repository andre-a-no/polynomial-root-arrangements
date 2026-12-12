"""The same chart moments linked to all second moments of the 27 word gaps."""
from focus56 import *
from lift55 import model as second_equalities,mul,ix,u,v
def matrix2(w,mode,D):
    A,E=full_rows(w);rows=makematrix(w,mode,D,(A,E));offset=rows.n;rows.n+=len(u);dim=offset-27
    g,pos=layout(w,*parse(mode.removeprefix('t')));n=sum(len(vs) for d,vs in g)-1;end=pos[n];h=np.array([int(pos[0]<=i<end) for i in range(27)])
    def equality(tag,ids,values):
        for s in (-1,1):rows.add((*tag,s),ids,[s*k for k in values],False)
    for j in range(27):
        I=[offset+int(ix[j,i]) for i in np.flatnonzero(h)];equality(('recon',j),[dim+j]+I,[1]+[-1]*len(I))
    exp=basis(n,D)[0];z=[(np.arange(27)>=a)&(np.arange(27)<b) for a,b in zip(pos[:n],pos[1:n+1])]
    for i in range(n):
        for j in range(i,n):
            weights=[]
            for e in exp:
                k=e[i]*(e[j]-int(i==j))
                weights.append(k*factorial(D-2)//prod(factorial(a) for a in e))
            full=mul(z[i].astype(np.int64),z[j].astype(np.int64));Y=np.flatnonzero(weights);X=np.flatnonzero(full)
            equality(('second',i,j),[*map(int,Y),*(offset+int(k) for k in X)],[*(weights[k] for k in Y),*(-int(full[k]) for k in X)])
    for i,row in enumerate(second_equalities(w,A,E)):
        ids=np.flatnonzero(row);equality(('vieta',i),[offset+int(j) for j in ids],[int(row[j]) for j in ids])
    return rows,A,offset
def cut(rows,A,offset,i,j):
    q=np.flatnonzero(A[i]);rows.add(('product',i,j),[offset+int(ix[j,k]) for k in q],[int(A[i,k]) for k in q],False)
def seek(w,mode,D):
    rows,A,off=matrix2(w,mode,D);chosen=set()
    for attempt in range(8):
        proof,vec=probe(rows)
        if proof:return proof
        if vec is None:return
        X=vec[off:][ix];V=(A/np.abs(A).sum(1)[:,None])@X;V/=np.maximum(X.max(0),1)[None,:]
        new=[]
        for j in range(27):
            for i in np.argsort(V[:,j])[:5]:
                if V[i,j]<-1e-8 and (int(i),j) not in chosen:new.append((int(i),j))
        if not new:return
        for i,j in new:cut(rows,A,off,i,j)
        chosen.update(new)
def verify2(w,mode,D,proof):
    rows,A,off=matrix2(w,mode,D)
    for tag in proof:
        if tag[0]=='product':
            _,i,j,c=tag;assert 0<=i<len(A) and 0<=j<27;cut(rows,A,off,i,j)
    lookup=dict(zip(rows.labels,range(len(rows.rows))));tot=[0]*rows.n;strict=False;seen=set()
    for *tag,c in proof:
        key=tuple(tag);assert type(c)==int and c>0 and key not in seen;seen.add(key);i=lookup[key]
        for j,k in zip(*rows.rows[i]):tot[j]+=k*c
        strict|=rows.diag[i][1]
    assert max(tot)<=0 and (min(tot)<0 or strict)
    return len(proof)
def sqjob(arg):
    ws,mode,d,j=arg
    with (d/f'{mode}.{j}.hits').open('w')as h:
        for w in ws:
            pr=seek(w,mode,6)
            if pr:print(json.dumps([w,'q'+mode,json.dumps([6,pr],separators=(',',':'))],separators=(',',':')),file=h,flush=True)
def main_sq():
    d=W/'squared';d.mkdir(exist_ok=True);fs={r['tail'] for r in csv.DictReader((S55/'results/derivative_families.tsv').open(),delimiter='\t') if r['status55']=='unresolved'}
    ws=[w for w in words() if any(signature(z)[0] in fs for z in (w,w[::-1]))];md=['t2'];jobs=[(ws[i:i+5],m,d,i) for i in range(0,len(ws),5) for m in md]
    with ProcessPoolExecutor(int(sys.argv[1]))as pool:
        for j,_ in enumerate(pool.map(sqjob,jobs)):
            if (j+1)%5==0:print(j+1,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':md,'degree':6,'separation_rounds':8}))
if __name__=='__main__':main_sq()
