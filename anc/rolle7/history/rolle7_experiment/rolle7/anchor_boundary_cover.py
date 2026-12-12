"""Rational Bernstein covers with full Hermite and Laguerre necessary conditions.

Floating point LPs/eigenvectors propose certificates only. verify_tree reconstructs
integer rows and checks each positive identity and every branch independently.
"""
from fractions import Fraction as F
from math import comb,gcd,lcm
from functools import reduce
import time,json,argparse
import numpy as np
from . import anchor_boundary as am

PAIRS=((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))

def integral(row):
    den=lcm(*(v.denominator if isinstance(v,F) else 1 for v in row))
    values=[int(v*den) for v in row];g=gcd(*values)
    return tuple(v//g for v in values) if g else tuple(values)

def box_rows(bounds):
    rows=[]
    def add(terms,c=0):
        r=[F(0)]*10;r[-1]=F(c)
        for i,v in terms:r[i]+=v
        rows.append(integral(r))
    for i,(lo,hi) in enumerate(bounds):add([(i,1)],-lo);add([(i,-1)],hi)
    for k,(i,j) in enumerate(PAIRS,3):
        l,u=bounds[i];a,b=bounds[j]
        add([(k,1)],-l*a);add([(k,-1)],u*b)
        if i==j:
            add([(i,l+u),(k,-1)],-l*u)
            for t in (l,(3*l+u)/4,(l+u)/2,(l+3*u)/4,u):add([(k,1),(i,-2*t)],t*t)
        else:
            add([(k,1),(j,-l),(i,-a)],l*a)
            add([(k,1),(j,-u),(i,-b)],u*b)
            add([(k,-1),(j,u),(i,a)],-u*a)
            add([(k,-1),(j,l),(i,b)],-l*b)
    return rows

def default_directions():return [(n,tuple(int(i==j) for i in range(n))) for n,start in am.model()[0]['blocks'] for j in range(n)]

def rows_for(array,key,bounds,directions):
    data,_,_,D=am.model();rows=[]
    for index,sign in am.signs(key):rows.append(integral((sign*array[index]).max(axis=(-2,-1)).tolist()))
    rows.extend(hermite_rows(array,directions))
    rows.append((0,)*9+(1,));strict=len(rows);rows.extend(box_rows(bounds))
    return rows,strict

def hermite_rows(array,directions):
    data=am.model()[0];rows=[];starts=dict(data['blocks'])
    for n,v in directions:
        if n not in starts or len(v)!=n or any(type(x)is not int for x in v) or not any(v):raise ValueError('Bad Hermite direction')
        weights=[sum(v[i]*v[k-i] for i in range(n) if 0<=k-i<n) for k in range(2*n-1)]
        tensor=sum((weights[k]*array[starts[n]+k] for k in range(2*n-1) if weights[k]),np.zeros_like(array[0]))
        rows.append(integral(tensor.max(axis=(-2,-1)).tolist()))
    return rows

def verify_identity(rows,strict,cert):
    total=[0]*10;seen=set();positive=False
    for index,weight in cert:
        if type(index)is not int or not 0<=index<len(rows) or index in seen or type(weight)is not int or weight<=0:raise ValueError('Invalid identity weight/index')
        seen.add(index);positive|=index<strict
        for j,a in enumerate(rows[index]):total[j]+=weight*a
    if not positive or any(total):raise ValueError('Integer identity is not a strict contradiction')

def find_identity(rows,strict):
    from scipy.optimize import linprog
    from flint import fmpq_mat
    matrix=np.array(rows,dtype=float).T;norm=np.maximum(np.max(np.abs(matrix),axis=0),1)
    A=matrix/norm;A=np.vstack((A,np.r_[np.ones(strict),np.zeros(len(rows)-strict)]));rhs=np.r_[np.zeros(10),1.]
    r=linprog(np.zeros(len(rows)),A_eq=A,b_eq=rhs,bounds=(0,None),method='highs',options={'time_limit':2,'threads':1})
    if not r.success:return None
    for tol in (1e-8,1e-12,0):
        support=np.flatnonzero(r.x>tol).tolist()
        if not support:continue
        mat=[[rows[i][j] for i in support]+[0] for j in range(10)]+[[int(i<strict) for i in support]+[1]]
        rr,rank=fmpq_mat(mat).rref()
        if rank!=len(support):continue
        values=[];good=True
        for j,index in enumerate(support):
            if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
            q=rr[j,len(support)];v=F(int(q.p),int(q.q))
            if v<0:good=False;break
            values.append((index,v))
        if not good:continue
        den=lcm(*(v.denominator for i,v in values));ints=[(i,int(v*den)) for i,v in values];g=gcd(*(v for i,v in ints))
        cert=[[i,v//g] for i,v in ints if v]
        try:verify_identity(rows,strict,cert)
        except ValueError:continue
        return cert
    return None

def primal(rows,strict):
    from scipy.optimize import linprog
    R=np.array(rows,dtype=float);R/=np.maximum(1,np.max(abs(R),axis=1))[:,None]
    A=np.column_stack((-R[:,:9],np.r_[np.ones(strict),np.zeros(len(rows)-strict)]))
    res=linprog(np.r_[np.zeros(9),-1.],A_ub=A,b_ub=R[:,9],bounds=[(0,1)]*9+[(None,1)],method='highs',options={'time_limit':2,'threads':1})
    return res.x[:9] if res.success else None

def center_moments(array,den,D):
    c=np.array([comb(D,i)/(1<<D) for i in range(D+1)])
    result=np.einsum('nkij,i,j->nk',np.asarray(array,dtype=float)/float(den),c,c)
    return [(n,result[start:start+2*n-1]) for n,start in am.model()[0]['blocks']]

def extra_directions(moments,point,old):
    # Shifted Vandermonde bases at numerical derivative-root proposals.
    # Transform each direction back and accept only integer exact identities.
    added=[];X=np.r_[point,1.]
    for n,coeff in moments:
        ss=coeff@X;H=np.array([[ss[i+j] for j in range(n)] for i in range(n)])
        coefficients=[1.]
        for k in range(1,n+1):coefficients.append(-sum(coefficients[k-j]*ss[j] for j in range(1,k+1))/k)
        centers=[0.,float(ss[1]/n)]
        for derivative in range(max(1,n-4),n):
            for root in np.roots(np.polyder(coefficients,derivative)):
                if abs(root.imag)<1e-6:centers.append(float(root.real))
        for center in centers:
            T=np.array([[comb(i,j)*(-center)**(i-j) if j<=i else 0 for j in range(n)] for i in range(n)])
            shifted=T@H@T.T;scale=np.sqrt(np.maximum(np.abs(np.diag(shifted)),1e-10));S=shifted/scale[:,None]/scale[None,:]
            eigen,U=np.linalg.eigh(S)
            for k in np.flatnonzero(eigen< -1e-7)[:2]:
                v=T.T@(U[:,k]/scale);v/=max(abs(v));w=np.rint(v*256).astype(int).tolist();g=gcd(*w)
                if not g:continue
                w=tuple(x//g for x in w)
                if next(x for x in w if x)<0:w=tuple(-x for x in w)
                direction=(n,w)
                if direction not in old and direction not in added:added.append(direction)
                if len(added)>=12:return added
    return added

class Search:
    def __init__(self,depth=10,nodes=500,seconds=60):self.depth=depth;self.budget=nodes;self.seconds=seconds
    def run(self,key):
        self.started=time.monotonic();self.nodes=0;self.leaves=0;self.deepest=0;self.key=key
        data,array,den,D=am.model();self.D=D
        tree=self.visit(array,den,[(F(0),F(1))]*3,default_directions(),0,[0]*5)
        return tree,{'nodes':self.nodes,'leaves':self.leaves,'max_depth':self.deepest,'seconds':round(time.monotonic()-self.started,2)}
    def visit(self,array,den,bounds,directions,depth,splits):
        if self.nodes>=self.budget or time.monotonic()-self.started>=self.seconds:return None
        self.nodes+=1;self.deepest=max(self.deepest,depth);directions=list(directions);moments=None
        rows,strict=rows_for(array,self.key,bounds,directions)
        for iteration in range(4):
            cert=find_identity(rows,strict)
            if cert:
                self.leaves+=1
                return {'directions':[[n,list(v)] for n,v in directions],'certificate':cert}
            point=primal(rows,strict)
            if point is None:break
            if moments is None:moments=center_moments(array,den,self.D)
            added=extra_directions(moments,point,directions)
            if not added:break
            rows=rows[:strict-1]+hermite_rows(array,added)+rows[strict-1:];strict+=len(added)
            directions.extend(added)
        if depth>=self.depth:return None
        # Shape axes dominate coefficient uncertainty; alternate with Y refinements.
        priorities=[splits[0],splits[1],splits[2]+1,splits[3]+1,splits[4]+1]
        axis=min(range(5),key=lambda j:priorities[j]);s2=splits.copy();s2[axis]+=1
        if axis<2:
            L,R=am.split(array,axis,self.D);newden=den*(1<<self.D)
            first=self.visit(L,newden,bounds,directions,depth+1,s2)
            if first is None:return None
            second=self.visit(R,newden,bounds,directions,depth+1,s2)
        else:
            j=axis-2;l,u=bounds[j];mid=(l+u)/2;b0=bounds.copy();b1=bounds.copy();b0[j]=(l,mid);b1[j]=(mid,u)
            first=self.visit(array,den,b0,directions,depth+1,s2)
            if first is None:return None
            second=self.visit(array,den,b1,directions,depth+1,s2)
        return {'axis':axis,'children':[first,second]} if second is not None else None

def verify_tree(key,tree):
    data,array,den,D=am.model();leaves=0;nodes=0
    def visit(array,bounds,node):
        nonlocal leaves,nodes
        nodes+=1
        if 'axis' not in node:
            directions=[(n,tuple(v)) for n,v in node['directions']]
            rows,strict=rows_for(array,key,bounds,directions);verify_identity(rows,strict,node['certificate']);leaves+=1;return
        axis=node['axis'];children=node['children']
        if type(axis)is not int or not 0<=axis<5 or len(children)!=2 or any(c is None for c in children):raise ValueError('Incomplete rational cover')
        if axis<2:
            L,R=am.split(array,axis,D);visit(L,bounds,children[0]);visit(R,bounds,children[1])
        else:
            j=axis-2;l,u=bounds[j];m=(l+u)/2;b0=bounds.copy();b1=bounds.copy();b0[j]=(l,m);b1[j]=(m,u)
            visit(array,b0,children[0]);visit(array,b1,children[1])
    visit(array,[(F(0),F(1))]*3,tree)
    return {'leaves':leaves,'nodes':nodes}

def main():
    import warnings
    warnings.filterwarnings('ignore',message='Unrecognized options detected')
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--workers',type=int,default=1);ap.add_argument('--limit',type=int,default=100000)
    ap.add_argument('--depth',type=int,default=12);ap.add_argument('--nodes',type=int,default=1000);ap.add_argument('--seconds',type=float,default=60);ap.add_argument('--tag',default='full');a=ap.parse_args()
    out=am.ROOT/'results/stage4';keys=[(k[0],tuple(k[1])) for k in json.loads((out/'quartic_anchor_keys.json').read_text())];keys=keys[a.start::a.workers]
    path=out/f'anchor_boundary_{a.tag}_{a.start}_{a.workers}.jsonl';previous=set()
    for old in out.glob('anchor_boundary_*.jsonl'):
        for line in old.read_text().splitlines():
            row=json.loads(line)
            if row['type']=='certificate':previous.add((row['key'][0],tuple(row['key'][1])))
    completed=set();certs=0
    if path.exists():
        for line in path.read_text().splitlines():
            row=json.loads(line);completed.add((row['key'][0],tuple(row['key'][1])));certs+=row['type']=='certificate'
    search=Search(a.depth,a.nodes,a.seconds);started=time.monotonic();done=len(completed)
    status={'done':done,'total':len(keys),'certificates':certs,'seconds':0}
    with open(path,'a') as f:
        for key in keys[:a.limit]:
            if key in previous or key in completed:continue
            tree,stats=search.run(key);done+=1
            row={'type':'unresolved','key':key,**stats}
            if tree:verify_tree(key,tree);row.update(type='certificate',tree=tree);certs+=1
            f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush()
            status={'done':done,'total':len(keys),'certificates':certs,'seconds':round(time.monotonic()-started,2),'last':stats}
            print(status,flush=True);path.with_suffix('.progress.json').write_text(json.dumps(status)+'\n')
        path.with_suffix('.stats.json').write_text(json.dumps(status,indent=2)+'\n')
if __name__=='__main__':main()
