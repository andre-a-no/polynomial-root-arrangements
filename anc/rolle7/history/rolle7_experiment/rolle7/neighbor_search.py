"""Targeted numerical proposals across adjacent-word boundaries.

Optimization cannot exclude anything. Only exact integer-root witnesses
checked by witnesses.verify_witness are accepted.
"""
import gzip,json,time,argparse,warnings
from pathlib import Path
import numpy as np
from scipy.optimize import minimize,LinearConstraint
from .quadratic import ordering
from .search import propose,certificate,reflected
from .witnesses import verify_witness

ROOT=Path(__file__).resolve().parents[1]

class Geometry:
    def __init__(self,word):self.order=ordering(word);self.last=None
    def evaluate(self,x):
        if self.last is not None and np.array_equal(x[:5],self.last):return self.values,self.grad
        r=np.r_[0.,x[:5],1.];c=np.poly(r);qs=[np.poly(np.delete(r,k)) for k in range(1,6)];nodes=list(r)
        J=[np.zeros(5)]+[np.eye(5)[i] for i in range(5)]+[np.zeros(5)]
        for j in range(1,7):
            dc=np.polyder(c,j);roots=np.roots(dc)
            if np.max(np.abs(roots.imag))>1e-7:raise ValueError('Numerical nonreal derivative roots')
            z=np.sort(roots.real);den=np.polyval(np.polyder(dc),z);jac=np.array([np.polyval(np.polyder(q,j),z)/den for q in qs]).T
            if not np.all(np.isfinite(jac)):raise ValueError('Singular numerical derivative geometry')
            nodes.extend(z);J.extend(jac)
        vals=np.array(nodes)[self.order];jac=np.array(J)[self.order]
        self.values=np.diff(vals);self.grad=np.diff(jac,axis=0);self.last=x[:5].copy()
        return self.values,self.grad
    def fun(self,x):return self.evaluate(x)[0]-x[5]
    def jac(self,x):return np.column_stack((self.evaluate(x)[1],-np.ones(27)))

def optimize(target,source,roots):
    r=np.array(roots,dtype=float);r=(r-r[0])/(r[-1]-r[0])
    word=target if sum(a!=b for a,b in zip(target,source))==2 else target[::-1]
    geom=Geometry(word);x=np.r_[r[1:-1],0.];x[-1]=min(geom.evaluate(x)[0])
    A=np.zeros((4,6))
    for i in range(4):A[i,i]=-1;A[i,i+1]=1
    res=minimize(lambda x:-x[5],x,jac=lambda x:np.array([0.,0.,0.,0.,0.,-1.]),method='SLSQP',
                 bounds=[(1e-7,1-1e-7)]*5+[(-1.,1.)],constraints=[LinearConstraint(A,1e-7,np.inf),{'type':'ineq','fun':geom.fun,'jac':geom.jac}],
                 options={'maxiter':70,'ftol':1e-11})
    final=np.r_[0.,res.x[:5],1.]
    if np.min(np.diff(final))<=0 or min(geom.evaluate(res.x)[0])<1e-9:return None
    proposal=propose(np.rint(final*2**36).astype(np.int64))
    if proposal is None:return None
    cert=certificate(proposal)
    if cert is None:return None
    verify_witness(proposal[0][::-1],reflected(cert),7)
    return {'word':proposal[0],'certificate':cert}

def main():
    warnings.filterwarnings('ignore',message='Values in x were outside bounds')
    ap=argparse.ArgumentParser();ap.add_argument('--seed',type=int,default=171300);ap.add_argument('--attempts',type=int,default=1000)
    ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=1);ap.add_argument('--targets',default='neighbor_targets.json');a=ap.parse_args()
    out=ROOT/'results/stage3';targets=json.loads((out/a.targets).read_text());keys=sorted(targets);rng=np.random.default_rng(a.seed);rng.shuffle(keys)
    with gzip.open(ROOT/'results/certificates_n7.jsonl.gz','rt') as f:known={json.loads(x)['word'] for x in f}
    for old in out.glob('neighbor_witnesses_*.jsonl.gz'):
        if old.with_suffix('.stats.json').exists():
            with gzip.open(old,'rt') as f:
                for line in f:known.add(json.loads(line)['word'])
    with gzip.open(ROOT/'results/stage2/unresolved_canonical.txt.gz','rt') as f:unresolved={w.strip() for w in f}
    suffix='' if a.workers==1 else f'_{a.start}_{a.workers}'
    path=out/f'neighbor_witnesses_{a.seed}{suffix}.jsonl.gz';t=time.monotonic();found=failed=0
    with gzip.open(path,'wt',compresslevel=6) as f:
        for i,key in enumerate(keys[a.start::a.workers][:a.attempts]):
            row=targets[key]
            try:r=optimize(key,row['source_word'],row['roots'])
            except (ValueError,FloatingPointError,np.linalg.LinAlgError):failed+=1;r=None
            if r and r['word'] not in known:
                if r['word'] not in unresolved:raise ValueError('New realization conflicts with an earlier exclusion')
                known.add(r['word']);found+=1;f.write(json.dumps(r,separators=(',',':'))+'\n');f.flush()
            stats={'attempted':i+1,'new_certified_pairs':found,'numerical_failures':failed,'seconds':round(time.monotonic()-t,2)}
            if (i+1)%100==0:path.with_suffix('.progress.json').write_text(json.dumps(stats)+'\n');print(stats,flush=True)
        path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
