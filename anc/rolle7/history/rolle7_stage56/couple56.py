"""Linear certificates coupling actual word gaps with monomials of selected gaps."""
from moment56 import *
from support50 import full_rows
def extend(rows,n,D,cut):
    # Sign of a linear form times every degree-(D-1) gap monomial.
    # Both closed halfspaces are valid children.
    ex,ids=basis(n,D-1)[0],basis(n,D)[1]
    for j,e in enumerate(ex):
        idx=[];values=[]
        for i,k in enumerate(cut):
            if k:
                a=list(e);a[i]+=1;idx.append(ids[tuple(a)]);values.append(k)
        rows.add(('c',*cut,j),idx,values,False)
def restore(rows,count,nnz):
    del rows.rows[count:];del rows.labels[count:];del rows.diag[count:];del rows.i[nnz:];del rows.j[nnz:];del rows.v[nnz:]
def certify(w,mode,D,depth):
    original=full_rows(w);base=makematrix(w,mode,D,original);g,pos=layout(w,*parse(mode.removeprefix('t')));n=sum(len(v) for d,v in g)-1
    exp=basis(n,D)[0];margin=np.array(margins(n,D),dtype=float)
    def visit(path):
        proof=prove(base)
        if proof:return ['L',proof]
        if len(path)==depth:return
        # Bisect the widest available comparison of neighbouring barycentric coordinates.
        # The choice affects effort only; both children must prove exclusion.
        a,b=[(0,3),(1,2),(0,1),(2,3)][len(path)%4]
        cut=tuple(int(i==a)-int(i==b) for i in range(n));sub=[]
        for sg in (-1,1):
            c=len(base.rows);k=len(base.i);extend(base,n,D,tuple(sg*i for i in cut));child=visit(path+[sg]);restore(base,c,k)
            if child is None:return
            sub.append(child)
        return ['B',list(cut),*sub]
    return visit([])
def replay_coupled(w,mode,D,tree):
    rows=makematrix(w,mode,D,full_rows(w));g,_=layout(w,*parse(mode.removeprefix('t')));n=sum(len(v) for d,v in g)-1
    def visit(t):
        if t[0]=='L':
            lookup={r:i for i,r in enumerate(rows.labels)};out=[0]*rows.n;strict=False;seen=set()
            for *tag,c in t[1]:
                key=tuple(tag);assert type(c)==int and c>0 and key not in seen;seen.add(key);i=lookup[key]
                for j,k in zip(*rows.rows[i]):out[j]+=c*k
                strict|=rows.diag[i][1]
            assert max(out)<=0 and (min(out)<0 or strict)
            return len(t[1])
        cmd,cut,l,r=t;assert cmd=='B' and len(cut)==n and all(type(k)==int for k in cut) and any(cut)
        total=1
        for sign,node in [(-1,l),(1,r)]:
            c=len(rows.rows);k=len(rows.i);extend(rows,n,D,tuple(sign*i for i in cut));total+=visit(node);restore(rows,c,k)
        return total
    return visit(tree)
def shard(arg):
    ws,mode,D,depth,d,j=arg
    with (d/f'{mode}.{j}.hits').open('w')as h:
        for w in ws:
            tree=certify(w,mode,D,depth)
            if tree:print(json.dumps([w,'k'+mode,json.dumps([D,tree],separators=(',',':'))],separators=(',',':')),file=h,flush=True)
def main():
    folder,modes,N,D,depth,workers=sys.argv[1:];fs={r['tail'] for r in csv.DictReader((S55/'results/derivative_families.tsv').open(),delimiter='\t') if r['status55']=='unresolved'}
    ws=sorted(words(),key=lambda w:(not any(signature(z)[0] in fs for z in (w,w[::-1])),hashlib.sha256((w+'coupled').encode()).digest()))[:int(N)];md=modes.split(',');d=W/folder;d.mkdir(exist_ok=True)
    jobs=[(ws[i:i+15],m,int(D),int(depth),d,i) for i in range(0,len(ws),15) for m in md]
    with ProcessPoolExecutor(int(workers))as pool:
        for j,_ in enumerate(pool.map(shard,jobs)):
            if (j+1)%10==0:print(j+1,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':md,'degree':int(D),'branch_depth':int(depth)}))
if __name__=='__main__':main()
