"""Exact one-parameter box certificates using septic Hermite forms.

Normalize P'=x^6-15x^4+b*x^3+c*x^2+d*x+e. The quadratic
derivative roots are -1,+1 and their mean is 0. Strict hyperbolicity
implies |b|<40 and v^T H_4(P) v>0 for every nonzero cubic vector v.
Only b^2 is nonlinear in H_4; its chord on a rational b interval gives
a necessary affine inequality. Exact Farkas identities on a binary cover
therefore exclude whole sign-pattern families.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd,lcm

MARKERS=(
 ((21,-28,42,-84,84,240),(-1,1,-1,1,0,-14),(3,-2,1,0,0,54),(-6,2,0,0,0,-150),(6,0,0,0,0,240)),
 ((0,0,0,0,1,0),(0,0,0,1,0,0),(0,0,1,0,0,0),(0,2,0,0,0,0),(6,0,0,0,0,0)),
 ((21,28,42,84,84,-240),(1,1,1,1,0,-14),(3,2,1,0,0,-54),(6,2,0,0,0,-150),(6,0,0,0,0,-240)))

def signature(w):
    p=[i for i,c in enumerate(w) if c=='5'];p.insert(1,w.index('6'))
    return tuple((-1)**sum(c==str(j) for c in w[x+1:]) for x in p for j in range(5))
def reflect(sig):return tuple((-1)**(j+1)*sig[5*(2-k)+j] for k in range(3) for j in range(5))
def integer_row(row):
    den=lcm(*(F(x).denominator for x in row));r=[int(x*den) for x in row];g=gcd(*r)
    if not g:raise ValueError('Zero necessary inequality')
    return tuple(x//g for x in r)

@lru_cache(None)
def directions():
    out=set()
    for scale in (2,3):
        for v in product(range(-2,3),repeat=4):
            if not any(v):continue
            r=tuple(v[j]*scale**(3-j) for j in range(4));g=gcd(*r);r=tuple(x//g for x in r)
            if next(x for x in r if x)<0:r=tuple(-x for x in r)
            out.add(r)
    return sorted(out)

@lru_cache(None)
def hermite_polynomials():
    # Coordinates b,c,d,e,C,constant,b^2. Newton sums of the monic 7P.
    S=[(0,0,0,0,0,7,0),(0,0,0,0,0,0,0),(0,0,0,0,0,42,0),
       (F(-21,4),0,0,0,0,0,0),(0,F(-28,3),0,0,0,882,0),
       (F(-735,4),0,F(-35,2),0,0,0,0),(0,-294,0,-42,0,18522,F(147,16))]
    return [tuple(sum(F(v[i]*v[j])*S[i+j][k] for i in range(4) for j in range(4)) for k in range(7)) for v in directions()]

def forms(sig,lo,hi):
    if len(sig)!=15 or any(s not in(-1,1) for s in sig):raise ValueError('Invalid fixed-marker signature')
    rows=[integer_row([s*x for x in row]) for s,row in zip(sig,[r for group in MARKERS for r in group])]
    rows.extend(((1,0,0,0,0,40),(-1,0,0,0,0,40)))
    # 8640-128c-9b^2 > 0, plus the nonnegative square (3b-t)^2.
    for t in range(-120,121,10):rows.append(integer_row((-6*t,-128,0,0,0,8640+t*t)))
    for p in hermite_polynomials():
        row=list(p[:6]);q=p[6]
        if q<0:raise ValueError('Incorrect Hermite quadratic coefficient')
        row[0]+=q*(lo+hi);row[5]-=q*lo*hi;rows.append(integer_row(row))
    strict=len(rows);rows.extend((integer_row((1,0,0,0,0,-lo)),integer_row((-1,0,0,0,0,hi))))
    return rows,strict

def verify_leaf(sig,lo,hi,cert):
    rows,strict=forms(sig,lo,hi);total=[0]*6;seen=set();has_strict=False
    for i,a in cert:
        if type(i)is not int or type(a)is not int or a<=0 or not 0<=i<len(rows) or i in seen:raise ValueError('Bad Hermite certificate')
        seen.add(i);has_strict |= i<strict
        for k,v in enumerate(rows[i]):total[k]+=a*v
    if any(total) or not has_strict:raise ValueError('Hermite Farkas identity failed')

def verify(sig,tree,lo=F(-40),hi=F(40)):
    if isinstance(tree,dict):verify_leaf(sig,lo,hi,tree['certificate']);return 1
    if not isinstance(tree,list) or len(tree)!=2:raise ValueError('Invalid interval cover')
    mid=(lo+hi)/2
    return verify(sig,tree[0],lo,mid)+verify(sig,tree[1],mid,hi)

def solve_leaf(sig,lo,hi):
    import numpy as np
    from scipy.optimize import linprog
    from flint import fmpq_mat
    rows,strict=forms(sig,lo,hi);A=np.vstack((np.array(rows,dtype=np.int64).T,[int(i<strict) for i in range(len(rows))]));rhs=np.r_[np.zeros(6),1.]
    norms=np.maximum(1,np.max(np.abs(A),axis=0));scaled=A.astype(float)/norms;scaled[-1]=A[-1]
    r=linprog(np.zeros(len(rows)),A_eq=scaled,b_eq=rhs,bounds=(0,None),method='highs',options={'threads':1,'time_limit':2.0})
    if not r.success:return None
    for tol in (1e-8,1e-12,0):
        support=np.flatnonzero(r.x>tol).tolist();rr,rank=fmpq_mat(np.column_stack((A[:,support],rhs)).astype(np.int64).tolist()).rref()
        if rank!=len(support):continue
        vals=[];good=True
        for j,i in enumerate(support):
            if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=rr[j,len(support)];v=F(int(q.p),int(q.q))
            if v<0:good=False;break
            vals.append((i,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints));cert=[[i,v//g] for i,v in ints if v]
        try:verify_leaf(sig,lo,hi,cert)
        except ValueError:continue
        return cert
    return None

def solve(sig,maxdepth=6,lo=F(-40),hi=F(40),depth=0):
    cert=solve_leaf(sig,lo,hi)
    if cert:return {'certificate':cert}
    if depth==maxdepth:return None
    mid=(lo+hi)/2;left=solve(sig,maxdepth,lo,mid,depth+1)
    if left is None:return None
    right=solve(sig,maxdepth,mid,hi,depth+1)
    if right is None:return None
    return [left,right]

def check_identities():
    import sympy as s
    b,c,d,e,C,x=s.symbols('b c d e C x');P=x**7/s.Integer(7)-3*x**5+b*x**4/4+c*x**3/3+d*x*x/2+e*x+C
    variables=(b,c,d,e,C);a=s.Poly(7*P,x).all_coeffs();S=[s.Integer(7)]
    for k in range(1,7):S.append(s.expand(-sum(a[j]*S[k-j] for j in range(1,k))-k*a[k]))
    H=s.Matrix(3,3,lambda i,j:S[i+j]);h=s.factor(H.det())
    if s.expand(h-s.Rational(343,16)*(8640-128*c-9*b*b))!=0:raise ValueError('Hermite determinant identity')
    for v,p in zip(directions(),hermite_polynomials()):
        lhs=s.expand(sum(v[i]*v[j]*S[i+j] for i in range(4) for j in range(4)))
        rhs=sum(s.Rational(z.numerator,z.denominator)*t for z,t in zip(map(F,p),variables+(s.Integer(1),b*b)))
        if s.expand(lhs-rhs)!=0:raise ValueError('Hermite direction identity')
    for point,group in zip((-1,0,1),MARKERS):
        for j,row in enumerate(group):
            z=s.Poly(s.diff(P,x,j).subs(x,point),*variables);ratio=None
            expression=sum(a*v for a,v in zip(row,variables+(s.Integer(1),)))
            q=s.cancel(expression/z.as_expr())
            if q.free_symbols or q<=0:raise ValueError('Marker evaluation identity')
    return {'directions':len(directions()),'newton_sums_checked':7,'marker_evaluations_checked':15}

def main():
    import argparse,gzip,json,time,warnings
    from pathlib import Path
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--stride',type=int,default=1);ap.add_argument('--depth',type=int,default=6);ap.add_argument('--limit',type=int,default=100000);a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];out=root/'results/stage3';known=set()
    with gzip.open(root/'results/certificates_n7.jsonl.gz','rt') as f:
        for line in f:
            sig=signature(json.loads(line)['word']);known.add(sig);known.add(reflect(sig))
    patterns=sorted({min(tuple(sig),reflect(sig)) for sig,n in json.loads((out/'hermite_patterns.json').read_text()) if tuple(sig) not in known})
    path=out/f'hermite_h4_depth{a.depth}_{a.start}_{a.stride}.jsonl';t=time.monotonic();excluded=0
    with open(path,'w') as f:
        for i,sig in enumerate(patterns[a.start::a.stride][:a.limit]):
            tree=solve(sig,a.depth)
            if tree is not None:
                leaves=verify(sig,tree);excluded+=1;f.write(json.dumps({'signature':list(sig),'tree':tree,'leaves':leaves},separators=(',',':'))+'\n');f.flush()
            stats={'processed':i+1,'total_unknown_patterns':len(patterns),'excluded_patterns':excluded,'seconds':round(time.monotonic()-t,2)}
            if (i+1)%20==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
        path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
