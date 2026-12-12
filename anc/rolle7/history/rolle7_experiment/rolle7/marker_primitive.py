"""Exact six-gap primitive certificates at a moving derivative root.

A marker splits one of the five sextic root gaps into two positive gaps.
Its derivative equation is imposed as an equality. Signs at the marker and
the mean yield necessary primitive-height inequalities with the constant
term eliminated. All accepted certificates are exact polynomial identities.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import gcd,lcm
from .primitive import add,scale,mul,primitive,divide,derivative,monomials

NV=6;ZERO=(0,)*NV
def const(c):return {ZERO:F(c)} if c else {}
def power(p,n):
    out=const(1)
    for _ in range(n):out=mul(out,p)
    return out
def evaluate(coeff,x):
    out={}
    for c in coeff[::-1]:out=add(mul(out,x),c)
    return out

@lru_cache(None)
def model(interval,paired=False):
    X=[{tuple(int(i==j) for j in range(NV)):F(1)} for i in range(NV)];allr=[{}]
    for x in X:allr.append(add(allr[-1],x))
    t=allr[interval+1];R=[r for i,r in enumerate(allr) if i!=interval+1]
    Q=[const(1)]
    for r in R:
        new=[{} for _ in range(len(Q)+1)]
        for i,p in enumerate(Q):new[i]=add(new[i],scale(mul(p,r),-1));new[i+1]=add(new[i+1],p)
        Q=new
    D=[Q]
    for _ in range(5):D.append(derivative(D[-1]))
    ant=[{}]+[scale(p,F(1,i+1)) for i,p in enumerate(Q)];heights=[evaluate(ant,r) for r in R]
    mean=scale(add(*R),F(1,6));fm=evaluate(ant,mean);ft=evaluate(ant,t);base=[];names=[]
    def append(p,name):base.append(primitive(p));names.append(name)
    for i in (0,2,4):
        for j in (1,3,5):
            if abs(i-j)==1:continue
            span=add(R[max(i,j)],scale(R[min(i,j)],-1));append(divide(add(heights[i],scale(heights[j],-1)),power(span,3)),('critical',i,j))
    for k in range(2,6):
        for i,r in enumerate(R):append(evaluate(D[k],r),('root_sign',k,i))
    for k in range(5):append(evaluate(D[k],mean),('mean_sign',k))
    for i,r in enumerate(R):append(add(mean,scale(r,-1)),('mean_position',i))
    for i,r in enumerate(R):append(divide(add(fm,scale(heights[i],-1)),power(add(mean,scale(r,-1)),2)),('mean_height',i))
    marker_eq=[]
    for k in range(6):
        p=primitive(evaluate(D[k],t));marker_eq.append(p);append(p,('marker_sign',k))
    append(add(t,scale(mean,-1)),('marker_mean_position',))
    for i,r in enumerate(R):append(divide(add(ft,scale(heights[i],-1)),power(add(t,scale(r,-1)),2)),('marker_height',i))
    append(divide(add(ft,scale(fm,-1)),add(t,scale(mean,-1))),('marker_mean_height',))
    if paired:
        other=add(scale(mean,2),scale(t,-1));fo=evaluate(ant,other)
        if evaluate(D[4],other)!=evaluate(D[4],t):raise ValueError('Quadratic-root reflection identity')
        for i,r in enumerate(R):append(add(other,scale(r,-1)),('other_position',i))
        for k in range(6):append(evaluate(D[k],other),('other_sign',k))
        append(add(other,scale(mean,-1)),('other_mean_position',))
        for i,r in enumerate(R):append(divide(add(fo,scale(heights[i],-1)),power(add(other,scale(r,-1)),2)),('other_height',i))
        append(divide(add(fo,scale(fm,-1)),add(other,scale(mean,-1))),('other_mean_height',))
        append(divide(add(fo,scale(ft,-1)),add(other,scale(t,-1))),('paired_height',))
    return base,names,marker_eq

def constraints(key):
    tail,ms,j,idx,ts=key[:5];paired=len(key)==6;os=key[5] if paired else None
    if len(key) not in(5,6) or (paired and (j!=4 or idx!=0 or os not in(-1,1))):raise ValueError('Invalid paired signature')
    pos=[[i for i,c in enumerate(tail) if c==str(k)] for k in range(6)]
    marker=pos[j][idx];mean=pos[5][0];interval=sum(x<marker for x in pos[0])-1
    if not 0<=interval<5 or j==5 or ms not in(-1,1) or ts not in(-1,1):raise ValueError('Invalid marker signature')
    base,names,eqs=model(interval,paired);out=[];other_marker=pos[4][1] if paired else None
    for p,name in zip(base,names):
        kind=name[0];s=1
        if kind=='root_sign':k,i=name[1:];s=(-1)**sum(x>pos[0][i] for x in pos[k])
        elif kind=='mean_sign':s=(-1)**sum(x>mean for x in pos[name[1]])
        elif kind=='mean_position':s=1 if mean>pos[0][name[1]] else -1
        elif kind in ('mean_height','marker_height'):
            i=name[1];s=ms if kind=='mean_height' else ts
            if (s==1 and i%2==0) or (s==-1 and i%2==1):continue
        elif kind=='marker_sign':
            k=name[1]
            if k==j:continue
            s=(-1)**sum(x>marker for x in pos[k])
        elif kind=='marker_mean_position':s=1 if marker>mean else -1
        elif kind=='marker_mean_height':
            if ms==ts:continue
            s=ts*(1 if marker>mean else -1)
        elif kind=='other_position':s=1 if other_marker>pos[0][name[1]] else -1
        elif kind=='other_sign':
            k=name[1]
            if k==4:continue
            s=(-1)**sum(x>other_marker for x in pos[k])
        elif kind=='other_mean_position':s=1 if other_marker>mean else -1
        elif kind=='other_height':
            i=name[1];s=os
            if (s==1 and i%2==0) or (s==-1 and i%2==1):continue
        elif kind=='other_mean_height':
            if ms==os:continue
            s=os*(1 if other_marker>mean else -1)
        elif kind=='paired_height':
            if ts==os:continue
            s=os # the other (right) quadratic marker is strictly larger
        out.append(scale(p,s))
    return [eqs[j]],out

def signatures(word,derivative=4,paired=False):
    from .primitive import signature
    tail,ms=signature(word);label=str(derivative+1)
    keys=[(tail,ms,derivative,k,(-1)**word[p+1:].count('0')) for k,p in enumerate(i for i,c in enumerate(word) if c==label)]
    if paired:
        if derivative!=4:raise ValueError('Paired mode requires the quadratic derivative')
        return [keys[0]+(keys[1][-1],)]
    return keys

def reflected_key(key):
    if len(key)==6:
        tail,ms,j,idx,ts,os=key
        return tail[::-1],-ms,j,0,-os,-ts
    tail,ms,j,idx,ts=key
    return tail[::-1],-ms,j,5-j-idx,-ts

def verify(key,cert):
    E,B=constraints(key);total={};seen=set();positive=False
    for kind,idx,mon,c in cert['terms']:
        if kind not in('E','B') or type(c)is not int or not c or (kind=='B' and c<0):raise ValueError('Bad coefficient')
        if len(mon)!=NV or any(type(v)is not int or v<0 for v in mon):raise ValueError('Bad monomial')
        polys=E if kind=='E' else [const(1)]+B
        if type(idx)is not int or not 0<=idx<len(polys):raise ValueError('Bad index')
        tag=(kind,idx,tuple(mon))
        if tag in seen:raise ValueError('Repeated term')
        seen.add(tag);term=mul(polys[idx],{tuple(mon):c})
        if any(sum(m)!=cert['degree'] for m in term):raise ValueError('Wrong homogeneous degree')
        total=add(total,term);positive |= kind=='B'
    if total or not positive:raise ValueError('Moving-marker identity failed')

def build_system(key,degree):
    import numpy as np
    E,B=constraints(key);basis=monomials(degree,NV);lookup={m:i for i,m in enumerate(basis)};columns=[];labels=[];bounds=[]
    for kind,polys in (('E',E),('B',[const(1)]+B)):
        for idx,p in enumerate(polys):
            if not p:continue
            d=sum(next(iter(p)))
            if d>degree:continue
            for mon in monomials(degree-d,NV):
                col=[0]*len(basis)
                for m,c in p.items():col[lookup[tuple(a+b for a,b in zip(m,mon))]]=int(c)
                columns.append(col);labels.append((kind,idx,mon));bounds.append((None,None) if kind=='E' else (0,None))
    A=np.vstack((np.array(columns,dtype=np.int64).T,[int(k=='B') for k,i,m in labels]));norms=np.maximum(1,np.max(np.abs(A),axis=0))
    return A,labels,bounds,norms

def recover(key,degree,A,labels,weights):
    import numpy as np
    from flint import fmpq_mat
    rhs=np.r_[np.zeros(A.shape[0]-1),1.]
    for tol in (1e-8,1e-12,0):
        support=np.flatnonzero(np.abs(weights)>tol).tolist();rr,rank=fmpq_mat(np.column_stack((A[:,support],rhs)).astype(np.int64).tolist()).rref()
        if rank!=len(support):continue
        vals=[];good=True
        for j,i in enumerate(support):
            if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=rr[j,len(support)];v=F(int(q.p),int(q.q))
            if labels[i][0]=='B' and v<0:good=False;break
            vals.append((i,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints))
        cert={'degree':degree,'terms':[[labels[i][0],labels[i][1],list(labels[i][2]),v//g] for i,v in ints if v]}
        try:verify(key,cert)
        except ValueError:continue
        return cert,0
    return None,99

def solve(key,degree=5):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csc_matrix
    A,labels,bounds,norms=build_system(key,degree)
    scaled=A.astype(float)/norms;scaled[-1]=A[-1];rhs=np.r_[np.zeros(A.shape[0]-1),1.]
    r=linprog(np.zeros(A.shape[1]),A_eq=csc_matrix(scaled),b_eq=rhs,bounds=bounds,method='highs',options={'threads':1,'time_limit':3.0,'maxiter':20000})
    if not r.success:return None,r.status
    return recover(key,degree,A,labels,r.x)

def solve_primal(key,degree=5):
    import numpy as np
    import highspy
    from scipy.sparse import csr_matrix
    A,labels,bounds,norms=build_system(key,degree);B=csr_matrix((A[:-1].astype(float)/norms).T)
    equality=np.array([kind=='E' for kind,i,mon in labels]);lp=highspy.HighsLp();lp.num_col_=B.shape[1];lp.num_row_=B.shape[0]
    lp.col_cost_=np.zeros(B.shape[1]);lp.col_lower_=np.full(B.shape[1],-np.inf);lp.col_upper_=np.full(B.shape[1],np.inf)
    lp.row_lower_=np.where(equality,0.,1.);lp.row_upper_=np.where(equality,0.,np.inf)
    lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=B.indptr;lp.a_matrix_.index_=B.indices;lp.a_matrix_.value_=B.data
    h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('time_limit',5.0)
    h.setOptionValue('solver','simplex');h.passModel(lp);h.run();status=h.getModelStatus()
    if status==highspy.HighsModelStatus.kOptimal:return None,2
    if status!=highspy.HighsModelStatus.kInfeasible:return None,4
    _,has,ray=h.getDualRay()
    if not has:return None,4
    if np.sum(ray[~equality])<0:ray=-ray
    return recover(key,degree,A,labels,ray)

def main():
    import argparse,gzip,json,time,warnings
    from pathlib import Path
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=5);ap.add_argument('--derivative',type=int,default=4)
    ap.add_argument('--start',type=int,default=0);ap.add_argument('--stride',type=int,default=1);ap.add_argument('--limit',type=int,default=1000000)
    ap.add_argument('--backend',choices=('dual','primal'),default='dual');ap.add_argument('--keys');ap.add_argument('--tag',default='');ap.add_argument('--paired',action='store_true');a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];out=root/'results/stage3';known=set();bad={tuple(x) for x in json.loads((out/'primitive_verified_bad.json').read_text())}
    with gzip.open(root/'results/certificates_n7.jsonl.gz','rt') as f:
        for line in f:
            w=json.loads(line)['word'];known.update(signatures(w,a.derivative,a.paired));known.update(signatures(w[::-1],a.derivative,a.paired))
    suffix=('_paired' if a.paired else '')+('' if a.backend=='dual' else '_primal')+('_'+a.tag if a.tag else '')
    path=out/f'marker_j{a.derivative}_d{a.degree}{suffix}_{a.start}_{a.stride}.jsonl.gz';t=time.monotonic();excluded=failed=0
    previous=set()
    for old in sorted(out.glob('marker_j*_d*_*_*.jsonl.gz')):
        if old==path or not old.with_suffix('.stats.json').exists():continue
        with gzip.open(old,'rt') as f:
            for line in f:
                r=json.loads(line);key=tuple(r['key']);previous.add(key);previous.add(reflected_key(key))
    if a.keys:keys=[tuple(k) for k in json.loads((out/a.keys).read_text())]
    else:
        with gzip.open(out/'after_primitive_d6.txt.gz','rt') as f:keys=sorted({key for w in f for key in signatures(w.strip(),a.derivative,a.paired) if key not in known and key[:2] not in bad})
    skipped=0
    with gzip.open(path,'wt',compresslevel=6) as f:
        for i,key in enumerate(keys[a.start::a.stride][:a.limit]):
            if key in previous:cert,status=None,2;skipped+=1
            else:cert,status=(solve_primal if a.backend=='primal' else solve)(key,a.degree)
            if cert:excluded+=1;f.write(json.dumps({'key':list(key),'certificate':cert},separators=(',',':'))+'\n');f.flush()
            if status not in(0,2):failed+=1
            stats={'processed':i+1,'total_keys':len(keys),'certificates':excluded,'previous_exclusions':skipped,'numerical_failures':failed,'seconds':round(time.monotonic()-t,2)}
            if (i+1)%50==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
        path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
