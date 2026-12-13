"""Universal mean/nearest-root/Ky Fan restrictions, degree-independent.

Search uses scipy; accepted obstructions are integer identities y E = z B,
where z is nonnegative and nonzero. B contains strictly positive forms.
"""
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm
from .words import validate_word

@lru_cache(None)
def node_forms(n):
    N=n*(n+1)//2
    nodes=[];k=0
    for j in range(n):nodes.append(list(range(k,k+n-j)));k+=n-j
    E=[];B=[]
    def row(terms):
        a=[0]*N
        for i,v in terms:a[i]+=v
        return a
    for j in range(n-1):E.append(row([(i,1) for i in nodes[j]]+[(nodes[-1][0],-(n-j))]))
    for j in range(n-2):
        m=n-j;x,y=nodes[j],nodes[j+1]
        for k in range(1,m):
            B.append(row([(y[k-1],m-k+1),(x[k-1],-(m-k)),(x[k],-1)]))
            B.append(row([(x[k-1],1),(x[k],k),(y[k-1],-(k+1))]))
        for k in range(1,m-1):
            B.append(row([(i,k) for i in x[:k+1]]+[(i,-k-1) for i in y[:k]]))
            B.append(row([(i,-k) for i in x[-k-1:]]+[(i,k+1) for i in y[-k:]]))
    return nodes,E,B

def forms(word,n=7):
    nodes,E,B=node_forms(n);counts=[0]*n;order=[]
    for c in word:
        j=int(c);order.append(nodes[j][counts[j]]);counts[j]+=1
    def gaps(row):
        s=0;out=[]
        for i in order[:0:-1]:s+=row[i];out.append(s)
        return out[::-1]
    d=len(word)-1
    return [gaps(e) for e in E],[[int(i==j) for j in range(d)] for i in range(d)]+[gaps(b) for b in B]

def verify(word,cert,n=7):
    validate_word(word,n);E,B=forms(word,n)
    for values,size in ((cert['equalities'],len(E)),(cert['positive'],len(B))):
        if len({i for i,a in values})!=len(values):raise ValueError('Duplicate coefficient')
        if not all(type(i)is int and type(a)is int and 0<=i<size and a!=0 for i,a in values):raise ValueError('Bad coefficient')
    if not cert['positive'] or any(a<=0 for i,a in cert['positive']):raise ValueError('Nonpositive weight')
    for k in range(len(word)-1):
        if sum(a*E[i][k] for i,a in cert['equalities'])!=sum(a*B[i][k] for i,a in cert['positive']):raise ValueError('Invalid identity')

class Solver:
    def __init__(self,n=7):
        import numpy as np
        self.n=n;self.nodes,E,B=node_forms(n);self.N=n*(n+1)//2
        self.E=np.array(E,dtype=np.int64);self.B=np.array(B,dtype=np.int64);self.I=np.eye(self.N-1,dtype=np.int64)
        self.bounds=[(None,None)]*(n-1)+[(0,None)]*(len(B)+self.N-1)
        self.obj=np.zeros(len(self.bounds));self.rhs=np.r_[np.zeros(self.N-1),1.0]
        self.last=np.r_[np.zeros(n-1),np.ones(len(B)+self.N-1)]

    def solve(self,w):
        import numpy as np
        from scipy.optimize import linprog
        count=[0]*self.n;order=[]
        for c in w:
            j=int(c);order.append(self.nodes[j][count[j]]);count[j]+=1
        E=np.cumsum(self.E[:,order[:0:-1]],axis=1)[:,::-1]
        B=np.vstack((self.I,np.cumsum(self.B[:,order[:0:-1]],axis=1)[:,::-1]))
        matrix=np.vstack((np.column_stack((E.T,-B.T)),self.last))
        r=linprog(self.obj,A_eq=matrix,b_eq=self.rhs,bounds=self.bounds,method='highs',options={'threads':1})
        if not r.success:return None,r.status
        for limit in (1000000,):
            values=[Fraction(float(x)).limit_denominator(limit) if abs(x)>1e-10 else Fraction(0) for x in r.x]
            den=lcm(*(v.denominator for v in values));a=[int(v*den) for v in values]
            g=gcd(*a);a=[x//g for x in a]
            cert={'equalities':[[i,x] for i,x in enumerate(a[:self.n-1]) if x],
                  'positive':[[i,x] for i,x in enumerate(a[self.n-1:]) if x]}
            try:verify(w,cert,self.n)
            except ValueError:continue
            return cert,0
        # Reconstruct the proposed basic support over Q, never accept residuals.
        from flint import fmpq_mat
        support=[i for i,x in enumerate(r.x) if abs(x)>1e-10]
        aug=np.column_stack((matrix[:,support],self.rhs)).astype(np.int64).tolist()
        reduced,rank=fmpq_mat(aug).rref()
        if rank==len(support):
            values=[Fraction(0)]*len(r.x)
            good=True
            for j,i in enumerate(support):
                if any(reduced[j,k] != int(j==k) for k in range(len(support))):good=False;break
                v=reduced[j,len(support)];values[i]=Fraction(int(v.p),int(v.q))
            if good:
                den=lcm(*(v.denominator for v in values));a=[int(v*den) for v in values];g=gcd(*a);a=[x//g for x in a]
                cert={'equalities':[[i,x] for i,x in enumerate(a[:self.n-1]) if x],
                      'positive':[[i,x] for i,x in enumerate(a[self.n-1:]) if x]}
                try:verify(w,cert,self.n)
                except ValueError:pass
                else:return cert,0
        return None,99

def main():
    import argparse,gzip,json,time,warnings
    from pathlib import Path
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--limit',type=int,default=1000)
    ap.add_argument('--stride',type=int,default=1);a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];solver=Solver();t=time.monotonic();processed=excluded=unreconstructed=0
    path=root/'results'/f'linear_{a.start}_{a.stride}.jsonl.gz'
    with gzip.open(root/'results/candidates_canonical.txt.gz','rt') as inp,gzip.open(path,'wt',compresslevel=5) as out:
        for i,line in enumerate(inp):
            if i<a.start or (i-a.start)%a.stride:continue
            w=line.strip();cert,status=solver.solve(w);processed+=1
            if status==99:unreconstructed+=1
            if cert:
                excluded+=1;out.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n')
            if processed%1000==0:
                stats={'processed':processed,'excluded_pairs':excluded,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride}
                path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n')
                if processed%10000==0:print(stats,flush=True)
            if processed>=a.limit:break
    stats={'processed':processed,'excluded_pairs':excluded,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
