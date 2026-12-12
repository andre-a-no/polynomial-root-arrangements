"""Products of certified regional shape inequalities with positive gap monomials."""
from couple56 import *
from model56 import primitives
from shape_bounds50 import vectors
from search53 import both_shapes
from verify53 import load_supports
@lru_cache(maxsize=3)
def mapshape(geom):
    n,one,X,known,p=primitives(geom);u=tuple(tuple(int(i==j) for j in range(n)) for i in range(n))
    return [tuple(x.get(e,0) for e in u) for x in X]
def addbounds(w,m,D,bounds,rows):
    g,pos=layout(w,*parse(m.removeprefix('t')));X=mapshape(g);idx=[pos.index(i) for i,c in enumerate(w) if c=='2']
    cuts=set()
    for dr,b in zip(vectors(),bounds):
        if b<=min(dr)*65536:continue
        row=[sum((65536*c-b)*(X[v][j]-X[u][j]) for u,v,c in zip(idx,idx[1:],dr)) for j in range(len(X[0]))]
        if min(row)<0:cuts.add(tuple(i//gcd(*row) for i in row))
    for cut in sorted(cuts):extend(rows,len(cut),D,cut)
def solve_shape(w,m,D,bounds):
    rows=makematrix(w,m,D);addbounds(w,m,D,bounds,rows);return prove(rows)
def verify_shape(w,m,D,bounds,proof):
    rows=makematrix(w,m,D);addbounds(w,m,D,bounds,rows);lookup=dict(zip(rows.labels,range(len(rows.rows))));tot=[0]*rows.n;strict=False;seen=set()
    for *tag,c in proof:
        key=tuple(tag);assert type(c)==int and c>0 and key not in seen;seen.add(key);i=lookup[key]
        for j,k in zip(*rows.rows[i]):tot[j]+=k*c
        strict|=rows.diag[i][1]
    assert max(tot)<=0 and (min(tot)<0 or strict)
    return len(proof)
def shard_shape(arg):
    mode,ws,D,j,d=arg
    with (d/f'{mode}.{j}.hits').open('w')as h:
        for w in ws:
            pr=solve_shape(w,mode,D,SD[w])
            if pr:print(json.dumps([w,'h'+mode,json.dumps([D,pr],separators=(',',':'))],separators=(',',':')),file=h,flush=True)
def main_shape():
    global SD
    folder,modes,N,D,workers=sys.argv[1:];fs={r['tail'] for r in csv.DictReader((S55/'results/derivative_families.tsv').open(),delimiter='\t') if r['status55']=='unresolved'}
    ws=sorted(words(),key=lambda w:(not any(signature(z)[0] in fs for z in (w,w[::-1])),hashlib.sha256((w+'shape56').encode()).digest()))[:int(N)];md=modes.split(',');d=W/folder;d.mkdir(exist_ok=True);SD=both_shapes()
    jobs=[(m,ws[i:i+15],int(D),i,d) for i in range(0,len(ws),15) for m in md]
    with ProcessPoolExecutor(int(workers))as pool:
        for j,_ in enumerate(pool.map(shard_shape,jobs)):
            if (j+1)%10==0:print(j+1,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':md,'degree':int(D)}))
if __name__=='__main__':main_shape()
