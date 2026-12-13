"""Optional search using HiGHS. Accept a result only after integer replay."""
import argparse
import numpy as np
from scipy.optimize import linprog
from verify82 import ARRAY,scale,offset,kernel,initial,KEYS,check,read_set,json,gzip,Path,verify_seeds,R
from gaps82 import rows,extra

def first(w):
    a,b,c=[i for i,d in enumerate(w) if d=='4']
    return a,b,c,w.index('5'),w.rindex('5'),w.index('6')

def cert(mat):
    B=np.array(mat,float)
    mx=np.max(abs(B),axis=1)
    mx[mx==0]=1;B/=mx[:,None]
    res=linprog([0]*27+[-1],A_ub=np.c_[-B,np.ones(len(B))],b_ub=np.zeros(len(B)),A_eq=[[1]*27+[0]],b_eq=[1],bounds=[(0,None)]*27+[(None,None)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    if not res.success:return None,1
    if res.fun<=1e-11:return None,res.fun
    x=-res.ineqlin.marginals/mx
    x/=x.max()
    for p in (25,40,55):
        co=[(int(i),int(round(x[i]*10.**p))) for i in np.flatnonzero(x>0) if round(x[i]*10.**p)]
        z=[sum(mat[i][j]*a for i,a in co) for j in range(27)]
        if max(z)<=0 and min(z)<0:return co,res.fun
    return None,res.fun

def matvals(w,l,h,m=2):
    return list(rows(w,l,h,scale))+list(extra(w,l,h,scale,m))
def prove_ineq(mat,keys,lower,upper):
    B=np.array(mat,float)
    mx=np.max(abs(B),axis=1)
    mx[mx==0]=1;B/=mx[:,None]
    A=-B
    z=np.zeros(len(mat))
    opts={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9}
    co=[]
    for key in keys:
        a,j,b=key;q=offset(key)
        for sg in (-1,1):
            c=[0]*a+[sg]*(j-a)+[0]*(27-j)
            # Fix total length at one. Use the resulting inequality to
            # recover the best bound certified over this particular triple.
            c=np.array(c,float)
            if a>0 or b<27:c[a:b]-=sg*(lower[q]+upper[q])/2/scale
            res=linprog(c,A_ub=A,b_ub=z,A_eq=[[1.]*27],b_eq=[1.],method='highs',options=opts)
            if not res.success:continue
            u=-res.ineqlin.marginals/mx
            if u.max()<=0:continue
            u/=u.max()
            comb=[(int(i),int(round(u[i]*1e34))) for i in np.flatnonzero(u>0) if round(u[i]*1e34)]
            v=[sum(mat[i][d]*t for i,t in comb) for d in range(27)]
            if max(v)<=0 and min(v)<0:return [],['gaps',2,comb]
            if max(v[:a]+v[b:],default=0)>0:continue
            x,y=max(v[a:j]),max(v[j:b])
            if x*y>=0:continue
            if x>0:
                cut=(-scale*y)//(x-y)
                if cut-lower[q]>(upper[q]-lower[q])//32:co.append((key,1,cut,comb))
            else:
                cut=(scale*y+y-x-1)//(y-x)
                if upper[q]-cut>(upper[q]-lower[q])//32:co.append((key,-1,cut,comb))
    return co,None

def tighten(w,l,h,nsteps,keys,budget):
    calls=[0]
    def rec(l,h,d):
        calls[0]+=1
        if calls[0]>budget:return
        if d and not fn(w.encode(),l,h,nsteps):return []
        m=matvals(w,l,h)
        c,u=cert(m)
        if c:return ['gaps',2,c]
        if d==len(keys):return
        k=keys[d]
        if isinstance(k,list):
            co,proof=prove_ineq(m,k,l,h)
            if proof:return proof
            for key,sg,cut,_ in co:
                q=offset(key)
                if sg==1:l[q]=max(l[q],cut)
                else:h[q]=min(h[q],cut)
            if any(l[offset(t[0])]>h[offset(t[0])] for t in co):return ['tight',co,[]]
            sub=rec(l,h,d+1)
            if sub is not None:return ['tight',co,sub]
            return
        q=offset(k);v=(l[q]+h[q])//2
        if not l[q]<v<h[q]:return
        hl=ARRAY.from_buffer_copy(h);hl[q]=v;lr=ARRAY.from_buffer_copy(l);lr[q]=v
        x=rec(l,hl,d+1)
        if x is None:return
        y=rec(lr,h,d+1)
        if y is not None:return [k,v,x,y]
    return rec(l,h,0),calls[0]
def axes(w):
    a,b,c,x,y,z=first(w)
    return [(0,i,27) for i in sorted(set([1,4,7,a,x,b,12,16,z,19,y,c,23,26]))]+[(x,b,y),(0,a,b),(0,x,b)]

def seq(w):
    a,b,c,x,y,z=first(w)
    K=[(0,j,27) for j in sorted(set([5,7,a,x,b,12,16,z,19,y,c,23]))]
    L=[(0,j,27) for j in sorted(set([a,x,b,y,18]))]
    M=[(0,j,27) for j in [2,6,9,13,16,20,22,25]]
    return [K,M,(x,b,y),L,(0,a,b),K,(0,x,b),L,(x,b,y),(0,4,b),M,(0,b,27),(0,a,b),(x,b,y)]

def seq2(w):
    a,b,c,x,y,z=first(w)
    K=[(0,j,27) for j in sorted(set([2,4,6,9,11,a,x,b,12,15,16,z,19,y,c,23,26]))]
    L=[(0,j,27) for j in sorted(set([2,5,a,x,12,b,y,18,22]))]
    M=[(0,j,27) for j in [3,6,9,13,16,20,22,25]]
    return [K,L,M,K,L,M,(0,x,b),L,(x,b,y),M,(0,a,b),L,(0,4,b),K,(0,b,27),L,(0,x,b),(x,b,y),M,(0,8,b),(0,a,b),(0,5,b),L,(0,b,27),(x,b,y),(0,a,b)]

def seq3(w):
    a,b,c,x,y,z=first(w)
    K=[(0,j,27) for j in sorted(set([4,8,a,x,b,13,16,z,19,y,c,23]))]
    L=[(0,j,27) for j in sorted(set([2,5,a,x,12,b,y,18,22]))]
    M=[(0,j,27) for j in [3,6,9,13,16,20,22,25]]
    return [K,L,(0,4,b),(0,x,b),L,(0,9,b),(x,b,y),M,(0,a,b),L,(0,4,b),(0,b,27),K,(0,x,b),(x,b,y),M,(0,8,b),(0,5,b),(0,b,27),(x,b,y)]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    ap=argparse.ArgumentParser()
    ap.add_argument('word')
    ap.add_argument('--plan',choices=['short','deep','wide','alternate'],default='deep')
    ap.add_argument('--initial',type=int,default=10)
    ap.add_argument('--passes',type=int,default=3)
    ap.add_argument('--nodes',type=int,default=112)
    ap.add_argument('--seeds',action='store_true',help='Use only the verified initial three-point restrictions for this word, if recorded')
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    w=args.word
    if w not in read_set('input.txt.gz'):ap.error('Specify a canonical word from the stage 81 remainder')
    assert 1<=args.initial<=64 and 1<=args.passes<=64 and args.nodes>0
    fn=kernel('factors')
    l,h=initial(w)
    seeds=[]
    if args.seeds:
        packet=json.load(gzip.open(R/'proofs.json.gz','rt')).get(w)
        if packet:seeds=packet[0]
    verify_seeds(w,1024,seeds,l,h,offset)
    for k in KEYS:
        q=offset(k)
        l[q]*=scale//1024
        h[q]*=scale//1024
    if fn(w.encode(),l,h,args.initial):
        ks={'short':[axes(w)]*4,'deep':seq(w),'wide':seq2(w),'alternate':seq3(w)}[args.plan]
        tree,num=tighten(w,l,h,args.passes,ks,args.nodes)
    else:tree=[]
    if tree is None:print('No certificate within search limits')
    else:
        data=[seeds,[args.initial,args.passes],'factors',tree]
        print(w,dict(check(w,data)))
        if args.output:
            with args.output.open('xb') as f:f.write(gzip.compress(json.dumps({w:data}).encode(),mtime=0))
