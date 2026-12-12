"""Exact positive-gap obstructions to a hyperbolic primitive of a sextic.

All polynomials and accepted identities are rational/integer. Numerical LP
searches only suggest a support, which is reconstructed and checked over Q.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import comb, gcd, lcm
from itertools import combinations_with_replacement

NV=5;ZERO=(0,)*NV
def const(c):return {ZERO:F(c)} if c else {}
def add(*polys):
    out={}
    for p in polys:
        for m,c in p.items():out[m]=out.get(m,0)+c
    return {m:c for m,c in out.items() if c}
def scale(p,c):return {m:v*c for m,v in p.items() if v*c}
def mul(p,q):
    out={}
    for a,u in p.items():
        for b,v in q.items():
            m=tuple(x+y for x,y in zip(a,b));out[m]=out.get(m,0)+u*v
    return {m:c for m,c in out.items() if c}
def power(p,n):
    out=const(1)
    for _ in range(n):out=mul(out,p)
    return out
def primitive(p):
    if not p:return {}
    den=lcm(*(v.denominator for v in p.values()));out={m:int(c*den) for m,c in p.items()};g=gcd(*out.values())
    return {m:c//g for m,c in out.items()}
def divide(p,q):
    p=dict(p);out={};lead=max(q)
    while p:
        m=max(p);d=tuple(a-b for a,b in zip(m,lead))
        if min(d)<0:raise ValueError('Non-polynomial quotient')
        t={d:p[m]/q[lead]};out=add(out,t);p=add(p,scale(mul(t,q),-1))
    return out
def evaluate(coeff,x):
    out={}
    for c in coeff[::-1]:out=add(mul(out,x),c)
    return out
def derivative(coeff):return [scale(c,i) for i,c in enumerate(coeff)][1:]
@lru_cache(None)
def monomials(degree,n=NV):
    if n==1:return ((degree,),)
    return tuple((i,)+tail for i in range(degree+1) for tail in monomials(degree-i,n-1))

@lru_cache(None)
def model():
    X=[{tuple(int(i==j) for j in range(NV)):F(1)} for i in range(NV)]
    R=[{}]
    for x in X:R.append(add(R[-1],x))
    Q=[const(1)]
    for r in R:
        new=[{} for _ in range(len(Q)+1)]
        for i,p in enumerate(Q):new[i]=add(new[i],scale(mul(p,r),-1));new[i+1]=add(new[i+1],p)
        Q=new
    D=[Q]
    for _ in range(5):D.append(derivative(D[-1]))
    ant=[{}]+[scale(p,F(1,i+1)) for i,p in enumerate(Q)]
    heights=[evaluate(ant,r) for r in R];mean=scale(add(*R),F(1,6));fm=evaluate(ant,mean)
    base=[];names=[]
    for i in (0,2,4):
        for j in (1,3,5):
            if abs(i-j)==1:continue
            span=add(R[max(i,j)],scale(R[min(i,j)],-1))
            diff=add(heights[i],scale(heights[j],-1));h=divide(diff,power(span,3))
            if mul(h,power(span,3))!=diff:raise ValueError('Integral quotient identity')
            base.append(primitive(h));names.append(('critical',i,j))
    for k in range(2,6):
        for i,r in enumerate(R):base.append(primitive(evaluate(D[k],r)));names.append(('root_sign',k,i))
    for k in range(5):base.append(primitive(evaluate(D[k],mean)));names.append(('mean_sign',k))
    # Also record the positions of the mean relative to the sextic roots.
    for i,r in enumerate(R):base.append(primitive(add(mean,scale(r,-1))));names.append(('mean_position',i))
    for i,r in enumerate(R):
        diff=add(fm,scale(heights[i],-1));sq=power(add(mean,scale(r,-1)),2);h=divide(diff,sq)
        if mul(h,sq)!=diff:raise ValueError('Mean-height quotient identity')
        base.append(primitive(h));names.append(('mean_height',i))
    return base,names

def constraints(tail,mean_sign=None):
    from .words import validate_word
    validate_word(tail,6)
    pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(6)]
    mean=pos[5][0];out=[]
    for p,name in zip(*model()):
        kind=name[0];s=1
        if kind=='root_sign':k,i=name[1:];s=(-1)**sum(x>pos[0][i] for x in pos[k])
        elif kind=='mean_sign':s=(-1)**sum(x>mean for x in pos[name[1]])
        elif kind=='mean_position':s=1 if mean>pos[0][name[1]] else -1
        elif kind=='mean_height':
            i=name[1]
            if mean_sign is None or (mean_sign==1 and i%2==0) or (mean_sign==-1 and i%2==1):continue
            s=mean_sign
        out.append(scale(p,s))
    return out

def signature(word):
    tail=''.join(str(int(c)-1) for c in word if c!='0')
    sign=(-1)**sum(c=='0' for c in word[word.index('6')+1:])
    return tail,sign

def verify(tail,sign,cert):
    polys=constraints(tail,sign);total={};seen=set()
    for ids,mon,c in cert['terms']:
        if type(c)is not int or c<=0 or len(mon)!=NV or any(type(v)is not int or v<0 for v in mon):raise ValueError('Bad term')
        key=(tuple(ids),tuple(mon))
        if key in seen:raise ValueError('Repeated term')
        seen.add(key);p=const(1)
        for i in ids:
            if type(i)is not int or not 0<=i<len(polys):raise ValueError('Bad polynomial index')
            p=mul(p,polys[i])
        if len(ids)>1:p=primitive(p)
        term=mul(p,{tuple(mon):c})
        if any(sum(m)!=cert['degree'] for m in term):raise ValueError('Wrong degree')
        total=add(total,term)
    if not seen or total:raise ValueError('Positive-polynomial identity failed')

def solve(tail,sign=None,degree=5,products=False):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csc_matrix
    from flint import fmpq_mat
    polys=constraints(tail,sign);basis=monomials(degree);lookup={m:i for i,m in enumerate(basis)}
    columns=[];labels=[]
    entries=[([],const(1))]+[([i],p) for i,p in enumerate(polys)]
    if products:
        entries += [([i,j],primitive(mul(p,q))) for i,p in enumerate(polys) for j,q in enumerate(polys[i:],i)
                    if p and q and sum(next(iter(p)))+sum(next(iter(q)))<=degree]
    for ids,p in entries:
        if not p:continue
        d=sum(next(iter(p)))
        if d>degree:continue
        for mon in monomials(degree-d):
            col=[0]*len(basis)
            for m,c in p.items():col[lookup[tuple(a+b for a,b in zip(m,mon))]]=int(c)
            columns.append(col);labels.append((ids,mon))
    A=np.vstack((np.array(columns,dtype=np.int64).T,np.ones(len(columns),dtype=np.int64)))
    norms=np.maximum(1,np.max(np.abs(A),axis=0));rhs=np.r_[np.zeros(len(basis)),1.]
    scaled=A.astype(float)/norms;scaled[-1]=1
    r=linprog(np.zeros(len(columns)),A_eq=csc_matrix(scaled),b_eq=rhs,bounds=(0,None),method='highs',options={'threads':1,'time_limit':3.0,'maxiter':20000})
    if not r.success:return None,r.status
    for tol in (1e-9,1e-13,0):
        support=np.flatnonzero(r.x>tol).tolist()
        reduced,rank=fmpq_mat(np.column_stack((A[:,support],rhs)).astype(np.int64).tolist()).rref()
        if rank!=len(support):continue
        values=[];good=True
        for j,i in enumerate(support):
            if any(reduced[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=reduced[j,len(support)];v=F(int(q.p),int(q.q))
            if v<0:good=False;break
            values.append((i,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in values));ints=[(i,int(v*den)) for i,v in values];g=gcd(*(v for i,v in ints))
        cert={'degree':degree,'terms':[[labels[i][0],list(labels[i][1]),v//g] for i,v in ints if v]}
        try:verify(tail,sign,cert)
        except ValueError:continue
        return cert,0
    return None,99

def main():
    import argparse,gzip,json,time,warnings
    from pathlib import Path
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=5);ap.add_argument('--start',type=int,default=0)
    ap.add_argument('--stride',type=int,default=1);ap.add_argument('--products',action='store_true');ap.add_argument('--limit',type=int,default=100000)
    a=ap.parse_args();root=Path(__file__).resolve().parents[1];out=root/'results/stage3';out.mkdir(exist_ok=True)
    with gzip.open(root/'results/stage2/unresolved_canonical.txt.gz','rt') as f:keys=sorted(set(signature(w.strip()) for w in f))
    with gzip.open(root/'results/certificates_n7.jsonl.gz','rt') as f:
        known=set()
        for line in f:
            w=json.loads(line)['word'];known.add(signature(w));known.add(signature(w[::-1]))
    # Known realizable signatures are retained without any numerical solve.
    path=out/f'primitive_d{a.degree}_p{int(a.products)}_{a.start}_{a.stride}.jsonl.gz'
    previous=set()
    for old in sorted(out.glob('primitive_d*_p*_*_*.jsonl.gz')):
        if old==path or '.progress' in old.name:continue
        try:
            with gzip.open(old,'rt') as f:
                for line in f:
                    r=json.loads(line);previous.add((r['tail'],r['sign']));previous.add((r['tail'][::-1],-r['sign']))
        except EOFError:pass
    t=time.monotonic();processed=excluded=controls=failures=skipped=0
    with gzip.open(path,'wt',compresslevel=6) as f:
        for tail,s in keys[a.start::a.stride]:
            processed+=1
            if (tail,s) in known:controls+=1
            elif (tail,s) in previous:skipped+=1
            else:
                cert,status=solve(tail,s,a.degree,a.products)
                if status not in (0,2):failures+=1
                if cert:excluded+=1;f.write(json.dumps({'tail':tail,'sign':s,'certificate':cert},separators=(',',':'))+'\n');f.flush()
            stats={'processed':processed,'excluded_signatures':excluded,'known_realizable':controls,'previous_exclusions':skipped,'numerical_failures':failures,'seconds':round(time.monotonic()-t,2)}
            if processed%100==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
            if processed>=a.limit:break
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
