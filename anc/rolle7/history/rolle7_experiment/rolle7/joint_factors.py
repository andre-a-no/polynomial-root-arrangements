"""Joint linear geometry of all 119 proper nonlinear factors of a septic.

All root means are eliminated symbolically. The 357 remaining coordinates
include the parent and all factor derivative roots, so a shared factor has
one set of coordinates in every deletion relation. Certificates are positive
integer combinations of strict linear inequalities equal to zero.
"""
from functools import lru_cache
from itertools import combinations
from fractions import Fraction
from math import gcd,lcm
import numpy as np
from .quadratic import model as parent_model,ordering
from .linear import node_forms
from .deletion_order import deletion_bounds

def lin(terms):
    out={}
    for c,v in terms:
        for i,a in v.items():out[i]=out.get(i,0)+c*a
    return {i:a for i,a in out.items() if a}

@lru_cache(None)
def model():
    full=tuple(range(7));pn,V,*_=parent_model();d=21
    parent=[{i:420*a for i,a in enumerate(v) if a} for v in V]
    Q={full:[[parent[i] for i in group] for group in pn]}
    subsets=[S for k in range(6,1,-1) for S in combinations(full,k)]
    for S in subsets:
        k=len(S);mean=lin([(1,parent[i]) for i in S]);mean={i:a//k for i,a in mean.items()}
        if any(a%k for a in lin([(1,parent[i]) for i in S]).values()):raise ValueError('Mean denominator')
        q=[[parent[i] for i in S]]
        for j in range(1,k):
            m=k-j;group=[];last=dict(mean)
            for _ in range(m-1):
                group.append(lin([(1,mean),(1,{d:420})]));last[d]=-420;d+=1
            group.append(last);q.append(group)
        Q[S]=q
    if d!=357:raise ValueError('Joint factor dimension')
    rows=[];lookup={};base=set()
    def put(v,isbase=True):
        if not v:raise ValueError('Zero strict inequality')
        g=gcd(*v.values());key=tuple(sorted((i,a//g) for i,a in v.items()))
        if key not in lookup:lookup[key]=len(rows);rows.append(key)
        idx=lookup[key]
        if isbase:base.add(idx)
        return idx
    def less(a,b):return put(lin([(-1,a),(1,b)]))
    for S,q in Q.items():
        k=len(S);flat=[v for group in q for v in group];_,_,B=node_forms(k)
        for b in B:put(lin([(a,v) for a,v in zip(b,flat) if a]))
        for j in range(k-1):
            for i,y in enumerate(q[j+1]):less(q[j][i],y);less(y,q[j][i+1])
    for S in [full]+subsets:
        k=len(S)
        if k<3:continue
        for r in S:
            T=tuple(x for x in S if x!=r)
            for j in range(1,k-1):
                for i,y in enumerate(Q[T][j]):less(Q[S][j][i],y);less(y,Q[S][j][i+1])
    for S in subsets:
        for x in S:
            if x==6 or x+1 in S:continue
            T=tuple(sorted((set(S)-{x})|{x+1}))
            for j in range(1,len(S)):
                for a,b in zip(Q[S][j],Q[T][j]):less(a,b)
    gaps={(a,b):put(lin([(-1,parent[a]),(1,parent[b])]),False) for a in range(28) for b in range(28) if a!=b}
    bounds={}
    for k in range(7):
        S=tuple(i for i in full if i!=k)
        for j in range(1,6):
            for i,y in enumerate(Q[S][j]):
                for p in range(28):
                    bounds[k,j,i,p,0]=put(lin([(1,y),(-1,parent[p])]),False)
                    bounds[k,j,i,p,1]=put(lin([(-1,y),(1,parent[p])]),False)
    return rows,base,gaps,bounds,d

def active_rows(word):
    rows,base,gaps,indices,d=model();order=ordering(word);active=set(base)
    active.update(gaps[a,b] for a,b in zip(order,order[1:]))
    for k in range(7):
        bounds=deletion_bounds(word,k)
        if bounds is None:raise ValueError('Prior combinatorial conflict')
        for j in range(1,6):
            for i,(lo,hi) in enumerate(bounds[j]):
                active.add(indices[k,j,i,order[lo],0]);active.add(indices[k,j,i,order[hi],1])
    return active

def verify(word,certificate):
    rows,_,_,_,d=model();active=active_rows(word);acc=[0]*d;seen=set()
    if not certificate:raise ValueError('Empty joint-factor certificate')
    for i,a in certificate:
        if type(i)is not int or type(a)is not int or a<=0 or i not in active or i in seen:raise ValueError('Bad joint-factor term')
        seen.add(i)
        for j,v in rows[i]:acc[j]+=a*v
    if any(acc):raise ValueError('Joint-factor identity failed')

class Solver:
    def __init__(self):
        import highspy
        from scipy.sparse import csr_matrix
        rows,base,_,_,d=model();self.rows=rows;self.d=d;self.active=set(base)
        ii=[];jj=[];vv=[]
        for i,row in enumerate(rows):
            for j,v in row:ii.append(i);jj.append(j);vv.append(v)
        A=csr_matrix((vv,(ii,jj)),shape=(len(rows),d),dtype=float);lp=highspy.HighsLp()
        lp.num_col_=d;lp.num_row_=len(rows);lp.col_cost_=np.zeros(d);lp.col_lower_=np.full(d,-np.inf);lp.col_upper_=np.full(d,np.inf)
        lp.row_lower_=np.array([1. if i in base else -np.inf for i in range(len(rows))]);lp.row_upper_=np.full(len(rows),np.inf)
        lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=A.indptr;lp.a_matrix_.index_=A.indices;lp.a_matrix_.value_=A.data
        self.h=highspy.Highs();self.h.setOptionValue('output_flag',False);self.h.setOptionValue('threads',1)
        self.h.setOptionValue('presolve','off');self.h.setOptionValue('solver','simplex');self.h.passModel(lp)
        self.h.setOptionValue('time_limit',3.0);self.h.setOptionValue('simplex_iteration_limit',20000)

    def solve(self,word):
        import highspy
        from flint import fmpq_mat
        active=active_rows(word);changed=sorted(active^self.active)
        if changed:
            lo=np.array([1. if i in active else -np.inf for i in changed]);self.h.changeRowsBounds(len(changed),np.array(changed,dtype=np.int32),lo,np.full(len(changed),np.inf))
        self.active=active;self.h.setOptionValue('time_limit',self.h.getRunTime()+3.0);self.h.run();status=self.h.getModelStatus()
        if status==highspy.HighsModelStatus.kOptimal:return None,2
        if status!=highspy.HighsModelStatus.kInfeasible:
            self.h.setBasis();self.h.setOptionValue('time_limit',self.h.getRunTime()+3.0);self.h.run();status=self.h.getModelStatus()
            if status==highspy.HighsModelStatus.kOptimal:return None,2
            if status!=highspy.HighsModelStatus.kInfeasible:return None,4
        _,has,ray=self.h.getDualRay()
        if not has:return None,4
        if sum(ray)<0:ray=-ray
        for tol in (1e-8,1e-12,0):
            support=np.flatnonzero(np.abs(ray)>tol).tolist()
            if not support or any(i not in active for i in support):continue
            mat=[[0]*len(support) for _ in range(self.d)]+[[1]*len(support)]
            for k,i in enumerate(support):
                for j,v in self.rows[i]:mat[j][k]=v
            aug=[row+[int(j==self.d)] for j,row in enumerate(mat)];rr,rank=fmpq_mat(aug).rref()
            if rank!=len(support):continue
            vals=[];good=True
            for j,i in enumerate(support):
                if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
                q=rr[j,len(support)];v=Fraction(int(q.p),int(q.q))
                if v<0:good=False;break
                vals.append((i,v))
            if not good:continue
            den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints));cert=[[i,v//g] for i,v in ints if v]
            try:verify(word,cert)
            except ValueError:continue
            return cert,0
        return None,99

def main():
    import argparse,gzip,json,time
    from pathlib import Path
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=1);ap.add_argument('--limit',type=int,default=10000000);a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];out=root/'results/stage3';out.mkdir(exist_ok=True)
    with gzip.open(out/'after_primitive_d5.txt.gz','rt') as f:allwords=[w.strip() for w in f]
    lo=len(allwords)*a.start//a.workers;hi=len(allwords)*(a.start+1)//a.workers;words=allwords[lo:hi]
    path=out/f'joint_factors_{a.start}_{a.workers}.jsonl';solver=Solver();t=time.monotonic();excluded=failures=0
    with open(path,'w') as f:
        for i,w in enumerate(words[:a.limit]):
            cert,status=solver.solve(w)
            if status not in (0,2):failures+=1
            if cert:excluded+=1;f.write(json.dumps({'word':w,'certificate':cert},separators=(',',':'))+'\n');f.flush()
            stats={'processed':i+1,'total':len(words),'excluded_pairs':excluded,'numerical_failures':failures,'seconds':round(time.monotonic()-t,2)}
            if (i+1)%100==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n')
            if (i+1)%1000==0:print(stats,flush=True)
        path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
