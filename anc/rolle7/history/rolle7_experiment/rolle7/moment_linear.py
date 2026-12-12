"""Exact rational linear consequences of the common second moment.

After centering, S_m=m(m-1)t^2, where +/-t are the two quadratic roots.
Uses Cauchy supporting planes and a triangle-inequality upper bound for t.
The integer rounding conditions are checked while constructing the forms.
"""
from functools import lru_cache
from itertools import product
from math import gcd,isqrt,lcm
from fractions import Fraction
from .linear import node_forms
from .words import validate_word

def compositions(total,slots):
    if slots==1:
        yield (total,);return
    for first in range(total+1):
        for tail in compositions(total-first,slots-1):yield (first,)+tail

@lru_cache(None)
def extra_node_forms(n=7,grid=4,den=1024):
    nodes,_,_=node_forms(n);N=n*(n+1)//2;center=nodes[-1][0];right=nodes[-2][1]
    rows=[];directions=[]
    for j in range(n-2):
        m=n-j;seen=set()
        for gaps in compositions(grid,m-1):
            x=[0]
            for g in gaps:x.append(x[-1]+g)
            a=[m*v-sum(x) for v in x];d=gcd(*a);a=tuple(v//d for v in a)
            if a in seen:continue
            seen.add(a);S=m*(m-1)*sum(v*v for v in a)
            num=isqrt(den*den*S)+1
            if not num*num>den*den*S:raise ValueError('Cauchy rounding')
            row=[0]*N;row[right]+=num;row[center]-=num
            for i,v in zip(nodes[j],a):row[i]-=den*v
            rows.append(row);directions.append({'degree':m,'vector':a,'num':num,'den':den})
    for j in range(n-2):
        m=n-j;row=[0]*N;row[right]-=den;row[center]+=den
        for k in range(1,m):
            num=isqrt(den*den*k*(m-k)//(m*m*(m-1)))+1
            if not num*num*m*m*(m-1)>den*den*k*(m-k):raise ValueError('Triangle rounding')
            row[nodes[j][k]]+=num;row[nodes[j][k-1]]-=num
        rows.append(row)
    return rows

def forms(word,n=7,grid=4):
    nodes,E,B=node_forms(n);extra=extra_node_forms(n,grid);counts=[0]*n;order=[]
    for c in word:
        j=int(c);order.append(nodes[j][counts[j]]);counts[j]+=1
    def gaps(row):
        s=0;out=[]
        for i in order[:0:-1]:s+=row[i];out.append(s)
        return out[::-1]
    d=len(word)-1
    return [gaps(e) for e in E],[[int(i==j) for j in range(d)] for i in range(d)]+[gaps(b) for b in B+extra]

def verify(word,certificate,n=7,grid=4):
    validate_word(word,n);E,B=forms(word,n,grid)
    total=[0]*(len(word)-1)
    for key,rows,sign in [('equalities',E,1),('positive',B,-1)]:
        seen=set()
        if key=='positive' and not certificate[key]:raise ValueError('Empty positive part')
        for i,a in certificate[key]:
            if type(i)is not int or type(a)is not int or not 0<=i<len(rows) or not a or i in seen:raise ValueError('Invalid coefficient')
            if key=='positive' and a<0:raise ValueError('Negative weight')
            seen.add(i)
            for k,v in enumerate(rows[i]):total[k]+=sign*a*v
    if any(total):raise ValueError('Identity failed')

class Solver:
    def __init__(self,n=7,grid=4):
        import numpy as np
        self.n=n;self.grid=grid;self.nodes,E,B=node_forms(n);self.N=n*(n+1)//2
        self.E=np.array(E,dtype=np.int64);self.B=np.array(B+extra_node_forms(n,grid),dtype=np.int64);self.I=np.eye(self.N-1,dtype=np.int64)
        self.bounds=[(None,None)]*(n-1)+[(0,None)]*(len(self.B)+self.N-1)
        self.obj=np.zeros(len(self.bounds));self.rhs=np.r_[np.zeros(self.N-1),1.0]
        self.last=np.r_[np.zeros(n-1),np.ones(len(self.B)+self.N-1)]

    def solve(self,w):
        import numpy as np
        from scipy.optimize import linprog
        from flint import fmpq_mat
        count=[0]*self.n;order=[]
        for c in w:
            j=int(c);order.append(self.nodes[j][count[j]]);count[j]+=1
        E=np.cumsum(self.E[:,order[:0:-1]],axis=1)[:,::-1]
        B=np.vstack((self.I,np.cumsum(self.B[:,order[:0:-1]],axis=1)[:,::-1]))
        matrix=np.vstack((np.column_stack((E.T,-B.T)),self.last))
        r=linprog(self.obj,A_eq=matrix,b_eq=self.rhs,bounds=self.bounds,method='highs',options={'threads':1})
        if not r.success:return None,r.status
        # Exact reconstruction of the proposed basic support.
        for tol in (1e-10,1e-14,0):
            support=[i for i,x in enumerate(r.x) if abs(x)>tol]
            aug=np.column_stack((matrix[:,support],self.rhs)).astype(np.int64).tolist()
            reduced,rank=fmpq_mat(aug).rref()
            if rank!=len(support):continue
            values=[Fraction(0)]*len(r.x);good=True
            for j,i in enumerate(support):
                if any(reduced[j,k] != int(j==k) for k in range(len(support))):good=False;break
                v=reduced[j,len(support)];values[i]=Fraction(int(v.p),int(v.q))
            if not good:continue
            den=lcm(*(v.denominator for v in values));a=[int(v*den) for v in values];g=gcd(*a);a=[x//g for x in a]
            cert={'equalities':[[i,x] for i,x in enumerate(a[:self.n-1]) if x],
                  'positive':[[i,x] for i,x in enumerate(a[self.n-1:]) if x]}
            try:verify(w,cert,self.n,self.grid)
            except ValueError:continue
            return cert,0
        return None,99

def main():
    import argparse,gzip,json,time,warnings
    from pathlib import Path
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--limit',type=int,default=1000);ap.add_argument('--stride',type=int,default=1)
    ap.add_argument('--grid',type=int,default=4);a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];outdir=root/'results/stage2';outdir.mkdir(exist_ok=True)
    solver=Solver(grid=a.grid);t=time.monotonic();processed=excluded=unreconstructed=0
    path=outdir/f'moment_{a.grid}_{a.start}_{a.stride}.jsonl.gz'
    with gzip.open(root/'results/unresolved_canonical.txt.gz','rt') as inp,gzip.open(path,'wt',compresslevel=5) as out:
        for i,line in enumerate(inp):
            if i<a.start or (i-a.start)%a.stride:continue
            w=line.strip();cert,status=solver.solve(w);processed+=1
            if status==99:unreconstructed+=1
            if cert:
                excluded+=1;out.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
            if processed%1000==0:
                stats={'processed':processed,'excluded_pairs':excluded,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride,'grid':a.grid}
                path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n')
                if processed%10000==0:print(stats,flush=True)
            if processed>=a.limit:break
    stats={'processed':processed,'excluded_pairs':excluded,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride,'grid':a.grid}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
