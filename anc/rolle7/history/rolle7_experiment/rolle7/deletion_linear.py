"""Root-deletion sign intervals and projected linear constraints.

All full-polynomial root means are eliminated exactly. For each deleted
factor, known strict intervals project its necessary linear inequalities
onto the parent nodes by taking their upper bounds.
"""
from functools import lru_cache
from math import gcd,lcm
from fractions import Fraction
from .linear import node_forms
from .quadratic import model,ordering
from .deletion_order import deletion_bounds,Checker
from .words import validate_word

@lru_cache(None)
def factor_forms():
    nodes,_,rows=node_forms(6);rows=[r.copy() for r in rows]
    for j in range(5):
        for k,y in enumerate(nodes[j+1]):
            for a,b in ((nodes[j][k],y),(y,nodes[j][k+1])):
                r=[0]*21;r[a]=-1;r[b]=1;rows.append(r)
    return [[(i,v) for i,v in enumerate(row) if v] for row in rows]

def forms(word,bounds_all=None):
    nodes,V,_,_,base=model(7);order=ordering(word);VV=[V[i] for i in order];d=21
    B=[[b-a for a,b in zip(VV[i],VV[i+1])] for i in range(27)]+[r.copy() for r in base]
    bounds_all=bounds_all or [deletion_bounds(word,k) for k in range(7)]
    if any(b is None for b in bounds_all):raise ValueError('Order conflict belongs to combinatorial stage')
    extra=[]
    for bounds in bounds_all:
        flat=[pair for row in bounds for pair in row];fixed=[a for a,b in bounds[0]]
        sum_fixed=[sum(VV[i][h] for i in fixed) for h in range(d)]
        for j in range(1,6):
            m=6-j;lo=[a for a,b in bounds[j]];hi=[b for a,b in bounds[j]]
            extra.append([6*sum(VV[i][h] for i in hi)-m*sum_fixed[h] for h in range(d)])
            extra.append([m*sum_fixed[h]-6*sum(VV[i][h] for i in lo) for h in range(d)])
        for terms in factor_forms():
            row=[0]*d
            for i,c in terms:
                endpoint=flat[i][1] if c>0 else flat[i][0]
                for h,v in enumerate(VV[endpoint]):row[h]+=c*v
            extra.append(row)
    # Remove identical positive rays only; their signs are unchanged.
    seen={tuple(r) for r in B}
    for row in extra:
        g=gcd(*row)
        if g:row=[v//g for v in row]
        key=tuple(row)
        if key not in seen:B.append(row);seen.add(key)
    return B

def verify(word,certificate):
    validate_word(word,7);B=forms(word);acc=[0]*21;seen=set()
    if not certificate:raise ValueError('Empty certificate')
    for i,a in certificate:
        if type(i)is not int or type(a)is not int or not 0<=i<len(B) or a<=0 or i in seen:raise ValueError('Invalid certificate')
        seen.add(i)
        for k,v in enumerate(B[i]):acc[k]+=a*v
    if any(acc):raise ValueError('Projected deletion identity failed')

class Solver:
    def __init__(self):self.order_checker=Checker()
    def solve(self,word):
        import numpy as np
        from scipy.optimize import linprog
        from flint import fmpq_mat
        all_bounds=[]
        for k in range(7):
            b=deletion_bounds(word,k)
            if b is None or not self.order_checker.compatible(b):return {'kind':'deletion_order','root_index':k},0
            all_bounds.append(b)
        B=forms(word,all_bounds);A=np.vstack((np.array(B,dtype=np.int64).T,np.ones(len(B),dtype=np.int64)));rhs=np.r_[np.zeros(21),1.0]
        res=linprog(np.zeros(len(B)),A_eq=A,b_eq=rhs,bounds=(0,None),method='highs',options={'threads':1})
        if not res.success:return None,res.status
        for tol in (1e-10,1e-14,0):
            support=[i for i,x in enumerate(res.x) if abs(x)>tol]
            aug=np.column_stack((A[:,support],rhs)).astype(np.int64).tolist();rr,rank=fmpq_mat(aug).rref()
            if rank!=len(support):continue
            vals=[];good=True
            for j,i in enumerate(support):
                if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
                v=rr[j,len(support)];vals.append((i,Fraction(int(v.p),int(v.q))))
            if not good:continue
            den=lcm(*(v.denominator for i,v in vals));values=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in values))
            cert=[[i,v//g] for i,v in values if v]
            try:verify(word,cert)
            except ValueError:continue
            return {'kind':'deletion_linear','certificate':cert},0
        return None,99

def main():
    import argparse,gzip,json,time,warnings
    from pathlib import Path
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--limit',type=int,default=1000);ap.add_argument('--stride',type=int,default=637);a=ap.parse_args()
    root=Path(__file__).resolve().parents[1];outdir=root/'results/stage2';outdir.mkdir(exist_ok=True)
    solver=Solver();t=time.monotonic();processed=excluded=unreconstructed=order_exclusions=0
    path=outdir/f'deletion_{a.start}_{a.stride}.jsonl.gz'
    with gzip.open(root/'results/unresolved_canonical.txt.gz','rt') as inp,gzip.open(path,'wt',compresslevel=5) as out:
        for i,line in enumerate(inp):
            if i<a.start or (i-a.start)%a.stride:continue
            w=line.strip();result,status=solver.solve(w);processed+=1
            if status==99:unreconstructed+=1
            if result:
                excluded+=1;order_exclusions+=result['kind']=='deletion_order';out.write(json.dumps(dict(word=w,**result),separators=(',',':'))+'\n')
            if processed%1000==0:
                stats={'processed':processed,'excluded_pairs':excluded,'order_pairs':order_exclusions,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride}
                path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n')
                if processed%10000==0:print(stats,flush=True)
            if processed>=a.limit:break
    stats={'processed':processed,'excluded_pairs':excluded,'order_pairs':order_exclusions,'unreconstructed':unreconstructed,'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
