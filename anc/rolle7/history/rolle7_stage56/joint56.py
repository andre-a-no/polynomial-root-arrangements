"""Different polynomial interpolation charts with one common set of 27 physical gaps."""
from shape56 import *
def merged(w,modes,D,shape):
    A,E=full_rows(w);models=[];sizes=[]
    for i,mode in enumerate(modes):
        t=makematrix(w,mode,D,(A,E));size=t.n-27
        if shape is not None and i==0:addbounds(w,mode,D,shape,t)
        models.append(t);sizes.append(size)
    data=Rows(sum(sizes)+27);shift=0
    for i,(r,n) in enumerate(zip(models,sizes)):
        for lab,(ids,v),(_,strict) in zip(r.labels,r.rows,r.diag):
            if lab[0] in ('a','e'):
                if i:continue
                key=('o',*lab)
            else:key=(i,*lab)
            cols=[j+shift if j<n else sum(sizes)+j-n for j in ids];data.add(key,cols,v,strict)
        shift+=n
    return data
def verify_joint(w,modes,D,shape,proof):
    rows=merged(w,modes,D,shape);lookup=dict(zip(rows.labels,range(len(rows.rows))));out=[0]*rows.n;used=set();strict=False
    for *tag,c in proof:
        key=tuple(tag);assert type(c)==int and c>0 and key not in used;used.add(key);i=lookup[key]
        for j,k in zip(*rows.rows[i]):out[j]+=c*k
        strict|=rows.diag[i][1]
    assert max(out)<=0 and (min(out)<0 or strict)
    return len(proof)
def sharejob(arg):
    ws,md,D,d,j=arg
    with (d/f'{j}.hits').open('w')as h:
        for w in ws:
            rows=merged(w,md,D,SD[w]);pr=prove(rows)
            if pr:print(json.dumps([w,'j'+'+'.join(md),json.dumps([D,pr],separators=(',',':'))],separators=(',',':')),file=h,flush=True)
def mainj():
    global SD
    folder,spec,N,workers=sys.argv[1:];md=spec.split('+');d=W/folder;d.mkdir(exist_ok=True);SD=both_shapes()
    fs={r['tail'] for r in csv.DictReader((S55/'results/derivative_families.tsv').open(),delimiter='\t') if r['status55']=='unresolved'}
    ws=sorted(words(),key=lambda w:(not any(signature(z)[0] in fs for z in (w,w[::-1])),hashlib.sha256((w+'joint56').encode()).digest()))[:int(N)]
    tasks=[(ws[i:i+10],md,6,d,i) for i in range(0,len(ws),10)]
    with ProcessPoolExecutor(int(workers))as pool:
        for j,_ in enumerate(pool.map(sharejob,tasks)):
            if (j+1)%10==0:print(j+1,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'modes':md,'degree':6}))
if __name__=='__main__':mainj()
