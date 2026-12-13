"""Second-moment certificates after exact elimination of all root means.

Independent variables are the first m-1 centered roots of every degree m;
the last root is minus their sum. 21 variables replace 27 gaps for n=7.
The verifier is standard-library-only. Search imports numpy/scipy/flint.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from fractions import Fraction
from math import gcd,lcm
from .linear import node_forms
from .words import validate_word

@lru_cache(None)
def model(n=7):
    nodes,_,base=node_forms(n);d=n*(n-1)//2;N=n*(n+1)//2
    V=[[0]*d for _ in range(N)];idx=0
    for group in nodes[:-1]:
        for node in group[:-1]:V[node][idx]=1;V[group[-1]][idx]=-1;idx+=1
    pairs=list(combinations_with_replacement(range(d),2))
    def mul(a,b):return [a[i]*b[j]+(a[j]*b[i] if i!=j else 0) for i,j in pairs]
    S=[]
    for group in nodes[:-1]:
        squares=[mul(V[node],V[node]) for node in group]
        S.append([sum(row[k] for row in squares) for k in range(len(pairs))])
    E=[[2*a-(n-j)*(n-j-1)*b for a,b in zip(S[j],S[-1])] for j in range(n-2)]
    B=[[sum(row[node]*V[node][k] for node in range(N)) for k in range(d)] for row in base]
    return nodes,V,pairs,E,B

def ordering(word,n=7):
    nodes,_,_,_,_=model(n);counts=[0]*n;order=[]
    for ch in word:
        j=int(ch);order.append(nodes[j][counts[j]]);counts[j]+=1
    return order

def verify(word,certificate,n=7):
    validate_word(word,n);nodes,V,pairs,E,B=model(n);order=ordering(word,n)
    G=[[b-a for a,b in zip(V[i],V[j])] for i,j in zip(order,order[1:])]
    gp=list(combinations_with_replacement(range(len(G)),2));total=[0]*len(pairs);used=set();required=set()
    def mul(a,b):return [a[i]*b[j]+(a[j]*b[i] if i!=j else 0) for i,j in pairs]
    for i,a in certificate['equalities']:
        if type(i)is not int or type(a)is not int or not 0<=i<len(E) or not a or i in used:raise ValueError('Bad equality')
        used.add(i)
        for k,v in enumerate(E[i]):total[k]+=a*v
    used=set()
    if not certificate['positive']:raise ValueError('Empty positive combination')
    for idx,a in certificate['positive']:
        if type(idx)is not int or type(a)is not int or idx<0 or a<=0 or idx in used:raise ValueError('Bad positive coefficient')
        used.add(idx)
        if idx<len(gp):
            i,j=gp[idx];row=mul(G[i],G[j]);required.update((i,j))
        else:
            i,j=divmod(idx-len(gp),len(G))
            if i>=len(B):raise ValueError('Bad positive index')
            row=mul(B[i],G[j]);required.add(j)
        for k,v in enumerate(row):total[k]-=a*v
    if any(total):raise ValueError('Quadratic identity failed')
    return sorted((order[k],order[k+1]) for k in required)

class Solver:
    def __init__(self,n=7):
        import numpy as np
        self.n=n;nodes,V,pairs,E,B=model(n);self.V=np.array(V,dtype=np.int64);self.E=np.array(E,dtype=np.int64);self.B=np.array(B,dtype=np.int64)
        self.ii=np.array([i for i,j in pairs]);self.jj=np.array([j for i,j in pairs]);self.diag=self.ii==self.jj
        self.gp=list(combinations_with_replacement(range(n*(n+1)//2-1),2))
    def solve(self,word,allowed_gaps=None):
        import numpy as np
        from scipy.optimize import linprog
        from flint import fmpq_mat
        order=ordering(word,self.n);G=self.V[order[1:]]-self.V[order[:-1]];ng=len(G)
        a=np.vstack((G[[i for i,j in self.gp]],np.repeat(self.B,ng,axis=0)))
        b=np.vstack((G[[j for i,j in self.gp]],np.tile(G,(len(self.B),1))))
        P=a[:,self.ii]*b[:,self.jj]+a[:,self.jj]*b[:,self.ii];P[:,self.diag]//=2
        selected=list(range(len(P)))
        if allowed_gaps is not None:
            allowed=set(allowed_gaps)
            selected=[k for k,(i,j) in enumerate(self.gp) if i in allowed and j in allowed]
            selected += [len(self.gp)+i*ng+j for i in range(len(self.B)) for j in range(ng) if j in allowed]
            P=P[selected]
        ne=len(self.E);last=np.r_[np.zeros(ne,dtype=np.int64),np.ones(len(P),dtype=np.int64)]
        A=np.vstack((np.column_stack((self.E.T,-P.T)),last));rhs=np.r_[np.zeros(A.shape[0]-1),1.0]
        r=linprog(np.r_[np.zeros(ne),np.ones(len(P))],A_eq=A,b_eq=rhs,bounds=[(None,None)]*ne+[(0,None)]*len(P),method='highs',options={'threads':1,'time_limit':3.0,'maxiter':20000})
        if not r.success:return None,r.status
        for tol in (1e-9,1e-13,0):
            support=[i for i,v in enumerate(r.x) if abs(v)>tol]
            aug=np.column_stack((A[:,support],rhs)).astype(np.int64).tolist()
            reduced,rank=fmpq_mat(aug).rref()
            if rank!=len(support):continue
            values=[];good=True
            for j,i in enumerate(support):
                if any(reduced[j,k]!=int(j==k) for k in range(len(support))):good=False;break
                q=reduced[j,len(support)];values.append((i,Fraction(int(q.p),int(q.q))))
            if not good:continue
            den=lcm(*(v.denominator for i,v in values));ints=[(i,int(v*den)) for i,v in values];g=gcd(*(v for i,v in ints))
            cert={'equalities':[[i,v//g] for i,v in ints if i<ne and v],
                  'positive':[[selected[i-ne],v//g] for i,v in ints if i>=ne and v]}
            try:edges=verify(word,cert,self.n)
            except ValueError:continue
            return {'certificate':cert,'edges':edges},0
        return None,99

def main():
    import argparse,gzip,json,time,warnings
    from pathlib import Path
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--limit',type=int,default=100);ap.add_argument('--start',type=int,default=0);ap.add_argument('--stride',type=int,default=637);a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];outdir=root/'results/stage2';outdir.mkdir(exist_ok=True)
    solver=Solver();t=time.monotonic();processed=excluded=unreconstructed=0
    path=outdir/f'quadratic_{a.start}_{a.stride}.jsonl.gz'
    with gzip.open(root/'results/unresolved_canonical.txt.gz','rt') as inp,gzip.open(path,'wt',compresslevel=5) as out:
        for i,line in enumerate(inp):
            if i<a.start or (i-a.start)%a.stride:continue
            w=line.strip();result,status=solver.solve(w);processed+=1
            if status==99:unreconstructed+=1
            if result:excluded+=1;out.write(json.dumps(dict(word=w,**result),separators=(',',':'))+'\n')
            if processed%100==0:
                stats={'processed':processed,'excluded_pairs':excluded,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride}
                path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
            if processed>=a.limit:break
    stats={'processed':processed,'excluded_pairs':excluded,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
