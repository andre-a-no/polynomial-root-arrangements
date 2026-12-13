"""Reconstruct the parent bounds and check each newly classified strict word."""
from base54 import *
from check52 import inherit,check_farkas,dual_rows,span
from verify53 import load_supports,full_rows,shape_rows
from verify51 import tag
from verify50 import normalized,tree_headers
from verify49 import supported
from cover49 import domains
from positive_checks import check_all
from controls import verify as check_positive
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import argparse,csv,subprocess,math,numpy as np
MODES=['fiber','backfine','back','levels','dbm','fine','cross','adaptive','joint','variance','spacing','twopoint']
def family(base,excluded,pos):
    count=lambda ws:Counter(signature(z)[0] for w in ws for z in (w,w[::-1]))
    B,X,Y=map(count,[base,excluded,pos]);rows=['tail\tcertified_oriented\tunknown_oriented\tstatus54\tstatus53'];tot=Counter();opened=set()
    with (S53/'results/derivative_families.tsv').open()as f:previous=list(csv.DictReader(f,delimiter='\t'))
    assert len(set(r['tail'] for r in previous))==len(previous)==2706
    for r in previous:
        t=r['tail'];assert B[t]==int(r['unknown_oriented'])
        certified=int(r['certified_oriented'])+Y[t];remain=B[t]-X[t]-Y[t];assert remain>=0
        status='extends' if certified else 'unresolved' if remain else 'does_not_extend';tot[status]+=1
        if status=='unresolved':opened.add(t)
        rows.append(f"{t}\t{certified}\t{remain}\t{status}\t{r['status53']}")
    n=sum(any(signature(t)[0] in opened for t in (w,w[::-1])) for w in set(base)-set(excluded)-set(pos))
    return '\n'.join(rows)+'\n',dict(tot),n
def audit_variance(w,A,E,r):
    from variance54 import specs,N,D
    terms,forms=specs(w);obj=[(s,span(l,u),span(a,b)) for l,u,a,b in terms for s in (1,-1)]
    for p,records in r['history']:
        dual_rows(A,E,p,obj,D)
        bounds=[[0,N] for _ in terms]
        for j,b,e,weights in p:
            k=j//2;v=N*(b-3*e)//D
            if j%2:bounds[k][1]=min(N,-v)
            else:bounds[k][0]=max(0,v)
        for i,s,ts in records:
            assert s in (1,-1);S,items=forms[i];g=np.zeros(27,dtype=np.int64);at=0
            for j,c in items:
                k=s*c;l,u=bounds[j];assert 0<=l<=u<=N
                x=span(*terms[j][:2]);h=span(*S)
                if k>0:g+=k*(N*(l+u)*x-l*u*h)
                else:
                    t=ts[at];at+=1;assert l<=t<=u
                    g+=k*(2*N*t*x-t*t*h)
            assert at==len(ts);A=np.vstack((A,g//math.gcd(*map(int,g))))
    check_farkas(A,E,r['dual'])
def spacing_system(w):
    from itertools import combinations
    layers=[[j for j in range(len(w)) if int(w[j])==i] for i in range(7)]
    variants=[];mandatory=[]
    for i,x in enumerate(layers):
        for j in range(i+1,6):
            t=j-i;y=layers[j]
            for k in range(1,len(y)):
                c=len(y)-k;m=len(x)-k
                xg=[span(a,b) for a,b in zip(x,x[k:])];yg=[span(a,b) for a,b in zip(y,y[k:])]
                mandatory.append(m*sum(yg)-c*sum(xg))
                for h in range(1,c):variants.append((m,c,xg,yg,h))
    return np.unique(mandatory,axis=0),variants
def audit_spacing(w,A,E,tree):
    from itertools import combinations
    rows,variants=spacing_system(w);A=np.vstack((A,rows))
    def walk(M,node):
        if node[0]=='closed':check_farkas(M,E,node[1]);return
        kind,s,I,children=node;assert kind=='split' and 0<=s<len(variants)
        m,c,x,y,h=variants[s];q,r=divmod(m*h,c)
        assert sorted(set(I))==I and len(I)==h and 0<=min(I)<=max(I)<c
        source=m*sum(y[i] for i in I);options=[]
        for full in combinations(range(m),q):
            base=source-c*sum(x[i] for i in full)
            if r:options.extend(base-r*x[b] for b in range(m) if b not in full)
            else:options.append(base)
        rows=np.unique(options,axis=0);assert len(rows)==len(children)
        for row,child in zip(rows,children):walk(np.vstack((M,row)),child)
    walk(A,tree)
def audit_two(w,A,E,r):
    from twopoint54 import rules,N
    from fractions import Fraction
    import sympy as sp
    x=sp.symbols('x');layers=[[i for i,c in enumerate(w) if int(c)==j] for j in range(7)];rows=[]
    for n,m,a,t,j,v in rules():
        p=sp.Poly((x**(a+1)*(x-1)**(m-a-1)),x).diff((x,t));b=sp.Rational(v,N)
        coeff=[sp.sign(p.diff((x,k)).eval(b)) for k in range(p.degree()+1)]
        nz=[v for v in coeff if v];above=sum(u!=z for u,z in zip(nz,nz[1:]));assert above<=p.degree()-j-1 and v<=N
        for reflected in (False,True):
            source=layers[7-n];der=layers[7-n+t];sg=-1 if reflected else 1
            if reflected:source=source[::-1];der=der[::-1]
            coeff=np.zeros(28,dtype=np.int64)
            for k,value in ((source[a],N-v),(source[m-1],v),(der[j],-N)):coeff[k]+=sg*value
            row=-coeff.cumsum()[:-1]
            if min(row)<0:rows.append(row//math.gcd(*map(int,row)))
    check_farkas(np.vstack((A,np.unique(rows,axis=0))),E,r['dual'])
def replay(ledger,workers):
    from search54 import cross_binary
    from dbm54 import build as dbmbin
    from levels54 import build as levelsbin
    from qpartial54 import emit as qemit
    from back54 import sbin,qcells
    from adaptive54 import build as adaptbin,face_text
    from couple54 import crossbin as jointbin
    from partial54 import emit as partialbin
    modes={r['mode'] for r in ledger}
    oldm={'fiber','cross','adaptive','joint','back','backfine'}
    support,old=load_supports({r['word'] for r in ledger},{r['word'] for r in ledger if r['mode'] in oldm})
    inherit()
    with TemporaryDirectory()as d:
        tmp=Path(d);bins={}
        if 'fine' in modes:
            bins['fine']=tmp/'fine';subprocess.run(['g++','-O3','-std=c++17','-I',S49,S52/'fine/replay_grid.cpp','-lgmpxx','-lgmp','-o',bins['fine']],check=True)
        for name,fn in [('dbm',dbmbin),('levels',levelsbin),('cross',cross_binary),('adaptive',adaptbin),('joint',jointbin)]:
            if name in modes:bins[name]=fn(tmp,True)
        if 'fiber' in modes:
            from build53 import emit as fiberbin
            bins['fiber']=fiberbin(tmp,True,False,True)
        if 'joint' in modes:bins['partial']=partialbin(tmp,True)
        if modes&{'back','backfine'}:
            bins['q1']=qemit(tmp);bins['q2']=qemit(tmp,True)
            for name in modes&{'back','backfine'}:bins[name]=sbin(tmp,True,name=='backfine')
        def job(r):
            mode=r['mode'];w=r['word'];A,E,s=support[w]
            if mode=='variance':audit_variance(w,A,E,r);return (0,0)
            if mode=='twopoint':audit_two(w,A,E,r);return (0,0)
            if mode=='spacing':audit_spacing(w,A,E,r['tree']);return (0,0)
            rev=r['reverse'];assert type(rev)==bool
            with TemporaryDirectory(dir=tmp)as sub:
                sub=Path(sub);raw=0;z,flip=tag(w,rev);lin=sub/'q.lin';cells=0
                if mode in oldm:
                    t,m,ks,boxes=domains(w,*inherit(),True,rev);flip=(t,m)!=signature(w)
                    z=next(k for k,f in (tag(w,False),tag(w,True)) if f==flip)
                    cuts=supported(old[w],flip)
                    lin.write_text(''.join(' '.join(map(str,[*a,b]))+'\n' for a,b in sorted(cuts.items())))
                    Path(str(lin)+'.s').write_text(''.join(' '.join(map(str,row))+'\n' for row in shape_rows(s,flip)))
                    plan=sub/'q.in';plan.write_text(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n');assert boxes
                if mode=='fiber':A=np.unique(np.vstack((A,spacing_system(w)[0])),axis=0)
                if mode in {'levels','joint','fiber'}:Path(str(lin)+'.x').write_text(full_rows(w,flip,A,E))
                if mode in {'back','backfine'}:
                    from search53 import shape_coeff
                    assert tuple(map(tuple,shape_coeff(s,flip)))==tuple(shape_rows(s,flip))
                    # Include every surviving box from the independent Q checker. The second cover can only enlarge the union.
                    lin,actual,n=qcells(w,rev,s,old[w],sub,bins['q1'],bins['q2'],14 if mode=='backfine' else 12,True)
                    assert actual==flip and n==r['cells'];cells+=len(boxes)
                if mode in {'levels','joint','fine','dbm','back','backfine'}:
                    buf=gzip.decompress((P/'runs'/mode/(w+'.tree.gz')).read_bytes());assert tree_headers(buf)==[z]
                    raw=len(buf.splitlines())-1;f=sub/'tree';f.write_bytes(buf);out=sub/'ok';cs=sub/'scuts'
                    rows=normalized(s,flip);factor=64 if mode in ('fine','backfine') else 1
                    cs.write_text(' '.join(map(str,[*z,len(rows)]))+'\n'+''.join(' '.join(map(str,[*v[:3],factor*v[3]]))+'\n' for v in rows))
                    extra=([lin,Path(str(lin)+'.cells')] if mode=='joint' else [lin,sub/'unused'] if mode=='levels' else [lin,w[::-1] if flip else w] if mode in ('back','backfine') else [])
                    subprocess.run([bins['partial' if mode=='joint' else mode],f,out,cs,*extra],check=True)
                    assert out.read_text().split()==list(map(str,z))
                if mode in {'cross','adaptive','joint','fiber'}:
                    if mode=='adaptive':
                        from adaptive54 import D
                        ids=[i for i,c in enumerate(w) if c!='0'];q=[i for i,c in enumerate(w) if c=='1']
                        pos=[np.array([int(k<i) for k in range(27)],dtype=object) for i in range(28)]
                        vectors=[pos[q[-1]]-pos[i] for i in ids[::-1]] if flip else [pos[i]-pos[q[0]] for i in ids]
                        h=pos[q[-1]]-pos[q[0]];M=np.vstack((A,E)).astype(object)
                        for d,b,offset,duals in r['planes']:
                            assert len(d)==21;v=D*sum(k*u for k,u in zip(d,vectors))-offset*h
                            for j,n in duals:
                                assert 0<=j<len(M) and (j>=len(A) or n>=0);v-=n*M[j]
                            assert b<=65536*(offset+2*min(0,min(v)))//D
                        Path(str(lin)+'.faces').write_text(face_text(r['planes']))
                    for rect in boxes:
                        out=sub/'q.ok';subprocess.run([bins[mode],plan,str({'cross':64,'joint':62,'adaptive':63,'fiber':62}[mode]),out,'independent',*map(str,rect),lin],check=True,stderr=subprocess.DEVNULL)
                        assert out.read_text().split()==[w];cells+=1
                return raw,cells
        with ThreadPoolExecutor(workers)as pool:res=list(pool.map(job,ledger))
        return sum(a for a,b in res),sum(b for a,b in res)
def verify(workers):
    assert __debug__ and workers>=1
    for line in (P/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1)
        with (P/f).open('rb') as s:assert hashlib.file_digest(s,'sha256').hexdigest()==h,f
    previous=json.loads((S53/'summary.json').read_text());m=json.loads((P/'summary.json').read_text())
    assert [previous[k] for k in ('lower','upper','gap','remaining_canonical')]==[104792,112608,7816,3908]
    base=set(words());assert len(base)==3908 and sorted(base)==words() and all(w<w[::-1] for w in base)
    ds={};allw=set();found={}
    intended={'back':1550,'backfine':820,'fine':1150,'dbm':2600,'fiber':2400,'levels':1100,'spacing':3908,'joint':1250,'cross':3908,'adaptive':700,'variance':470,'twopoint':3908}
    salts={'cross':'cross54','fine':'fine54','levels':'levels54','variance':'variance54','twopoint':'two54','fiber':'fiber54','adaptive':'adaptive54','spacing':'spacing54'}
    for mode in MODES:
        tested=lines(P/'runs'/(mode+'.targets.gz'));done=lines(P/'runs'/(mode+'.found.gz'))
        sequence=ordered(salts.get(mode,mode))
        if mode in ('fine','backfine'):
            old=set(lines(S52/'runs/fine_reg.targets.gz' if mode=='fine' else S53/'runs/fine_a.targets.gz'))
            sequence.sort(key=lambda w:(not open_first(w),w in old))
        assert tested==sorted(sequence[:intended[mode]]),mode
        assert len(tested)==intended[mode] and tested==sorted(set(tested)) and done==sorted(set(done)) and set(done)<=set(tested)<=base
        found[mode]=set(done);ds[mode]=set(done)-allw;allw.update(done)
        assert m['passes'][mode]==[len(tested),len(done),len(ds[mode])]
    assert sorted(allw)==lines(P/'results/excluded_canonical.txt.gz')
    records=list(map(json.loads,lines(P/'results/certificates.jsonl.gz')))
    ledger=list(map(json.loads,lines(P/'runs/replays.jsonl.gz')));D={(r['mode'],r['word']):r for r in ledger}
    assert len(ledger)==len(D) and set(D)=={(k,w) for k,v in found.items() for w in v}
    assert len(records)==len(allw) and {r['word'] for r in records}==allw
    assert all(r['word'] in ds[r['mode']] and D[r['mode'],r['word']]==r for r in records)
    posrows=json.loads((P/'positive.json').read_text())['witnesses'];pos={r['word'] for r in posrows}
    assert len(pos)==len(posrows) and pos<=base-allw and check_all(posrows)==len(pos)
    for r in posrows:check_positive(r['word'],r['certificate'])
    rem=sorted(base-allw-pos);assert rem==lines(P/'results/unresolved_canonical.txt.gz')
    lo=104792+2*len(pos);hi=112608-2*len(allw)
    assert [lo,hi,hi-lo,len(rem),7816-hi+lo,len(allw),len(pos)]==[m[k] for k in ('lower','upper','gap','remaining_canonical','gain','canonical_exclusions','canonical_realizations')]
    assert hi-lo==2*len(rem)
    fam,status,n=family(base,allw,pos);assert fam==(P/'results/derivative_families.tsv').read_text() and status==m['family_status'] and n==m['remaining_in_open_families']
    nodes,cells=replay(ledger,workers);assert nodes==m['proof_nodes'] and cells==m['q_domains']
    print('Verified',len(allw),'canonical exclusions,',len(pos),'realizations,',nodes,'tree nodes and',cells,'four-dimensional starting domains.')
    print(json.dumps({k:m[k] for k in ('lower','upper','gap','remaining_canonical','gain')}))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=4);verify(p.parse_args().workers)
