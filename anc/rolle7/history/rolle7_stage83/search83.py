"""Optional search with SciPy. The separate integer verifier checks the result."""
import argparse
import gzip
import json
from itertools import product
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.optimize import linprog
from verify83 import (KEYS, ARRAY, R, scale, check, read_set, initial,
                      offset, verify_seeds, kernel)
from mixed83 import mixed
from ratio83 import envelope
from controls80 import extended,row6
from mirror81 import mirror

def first(w):
    a,b,c=[i for i,d in enumerate(w) if d=='4']
    return a,b,c,w.index('5'),w.rindex('5'),w.index('6')

class Model:
    def __init__(self,m):
        self.m=m
        M=np.array(m,float)
        self.mx=np.max(abs(M),axis=1)
        self.mx[self.mx==0]=1
        self.M=M/self.mx[:,None]
        self.N=M.shape[1]

    def solve(self,c):
        opts={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9}
        v=linprog(c,A_ub=-self.M,b_ub=np.zeros(len(self.m)),A_eq=[[1.]*self.N],b_eq=[1.],method="highs",options=opts)
        if v.success:
            return SimpleNamespace(row_dual=np.r_[-v.ineqlin.marginals,0],col_value=v.x)
        return None

    def combo(self,r):
        x=np.array(r.row_dual[:-1])/self.mx
        if x.max()<=0:return None,None
        x/=x.max()
        co=[(int(i),int(round(x[i]*1e34))) for i in np.flatnonzero(x>0) if round(x[i]*1e34)]
        m=self.m
        v=[sum(t*m[i][j] for i,t in co) for j in range(self.N)]
        return v,co
def keyset(w,B,method):
    a,b,c,x,y,z=first(w)
    ks=[(0,j,B) for j in range(1,B)]
    ks.extend([(x,b,y) if y<=B else (0,x,b),(0,a,b),(0,x,b),(0,x,B),(0,5,b)])
    for d in range(1,7):
        X=[i for i,t in enumerate(w[:B+1]) if int(t)==d-1]
        Y=[i for i,t in enumerate(w[:B+1]) if int(t)==d]
        for j,t in enumerate(Y):
            if j+1>=len(X):break
            i,k=X[j:j+2]
            ks.append((i,t,k))
            if method>0 and j:ks.append((X[j-1],i,t))
            if method>0 and j+2<len(X):ks.append((t,k,X[j+2]))
    if method>1:
        ks.extend((0,i,b) for i in range(1,b))
        ks.extend((a,i,B) for i in range(a+1,B))
        ks.extend((0,i,x) for i in range(1,x))
        ks.extend((x,i,B) for i in range(x+1,B))
    return [q for q in dict.fromkeys(ks) if 0<=q[0]<q[1]<q[2]<=B]
def bounds(m,K,A,B,l,h,p):
    N=B-A
    model=Model(m)
    cuts=[]
    for key in K:
        i,j,k=key
        q=offset(key)
        if h[q]-l[q]<5:continue
        for sg in (-1,1):
            v0=(h[q] if sg==1 else l[q])/scale
            c=np.zeros(N);c[i-A:j-A]=sg
            if (i,k)!=(A,B):c[i-A:k-A]-=sg*v0
            r=model.solve(c)
            if r is None:
                co,score=contradiction(m,N)
                if co:return None,['proj',p,co]
                return cuts,None
            if (i,k)!=(A,B):
                d=sum(r.col_value[i-A:k-A])
                if d<=1e-10:continue
                q0=sum(r.col_value[i-A:j-A])/d
                if sg*(q0*scale-(l[q] if sg>0 else h[q]))<(h[q]-l[q])/128:continue
                c[i-A:k-A]-=sg*(q0-v0)
                r=model.solve(c)
                if r is None:continue
            v,co=model.combo(r)
            if not co:continue
            if max(v)<=0 and min(v)<0:return [],['proj',p,co]
            val=envelope(key,v,l,h,scale,A,B)
            if val is None:continue
            x,y=val
            if x*y>=0:continue
            if x>0:
                cut=(-scale*y)//(x-y)
                if cut-l[q]>(h[q]-l[q])//64:cuts.append((key,1,cut,co))
            else:
                cut=(scale*y+y-x-1)//(y-x)
                if h[q]-cut>(h[q]-l[q])//64:cuts.append((key,-1,cut,co))
    return cuts,None
def contradiction(mat,N):
    B=np.array(mat,float)
    mx=np.max(abs(B),axis=1)
    mx[mx==0]=1;B/=mx[:,None]
    res=linprog([0]*N+[-1],A_ub=np.c_[-B,np.ones(len(B))],b_ub=np.zeros(len(B)),A_eq=[[1]*N+[0]],b_eq=[1],bounds=[(0,None)]*N+[(None,None)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    if not res.success:return None,1
    if res.fun<=1e-11:return None,res.fun
    x=-res.ineqlin.marginals/mx
    x/=x.max()
    for p in (25,40,55):
        co=[(int(i),int(round(x[i]*10.**p))) for i in np.flatnonzero(x>0) if round(x[i]*10.**p)]
        z=[sum(mat[i][j]*a for i,a in co) for j in range(N)]
        if max(z)<=0 and min(z)<0:return co,res.fun
    return None,res.fun

def solve(A):
    for k,r in enumerate(A):
        if max(r)<=0:return [(k,1)]
    B=np.array(A,dtype=float)
    mx=np.max(abs(B),axis=1);B/=mx[:,None]
    target=np.array([0.]*(B.shape[1])+[-1.])
    res=linprog(target,A_ub=np.c_[-B,np.ones(len(B))],b_ub=np.zeros(len(B)),A_eq=[np.r_[np.ones(B.shape[1]),0]],b_eq=[1],bounds=(0,None),method='highs')
    if res.status==2:
        # Search for a positive margin in the dual.
        res=linprog(np.r_[np.zeros(len(B)),-1],A_ub=np.c_[B.T,np.ones(B.shape[1])],b_ub=np.zeros(B.shape[1]),A_eq=[np.r_[np.ones(len(B)),0]],b_eq=[1],bounds=(0,None),method='highs')
        if not res.success:return
        x=res.x[:-1]/mx
    elif res.success and res.x[-1]<1e-10:x=-res.ineqlin.marginals/mx
    else:return
    if max(x)<=0:return
    x/=max(x)
    for power in (9,14,20,35,65):
        cert=[(k,round(v*10**power)) for k,v in enumerate(x) if v>0 and round(v*10**power)]
        if cert and all(sum(v*A[k][i] for k,v in cert)<=0 for i in range(B.shape[1])):return cert
def split2(A,sign,budget):
    dim=len(sign)
    C=[]
    for r in A:
        ls=[]
        for t in r:
            v=max(map(abs,t))
            if v:ls.append(tuple(s*x*((1<<512)//v) for s,x in zip(sign,t)))
        if not ls:return
        C.append(ls)
    def dfs(boxes):
        budget[0]-=1
        if budget[0]<0:return
        m=[tuple(map(max,zip(*r))) for r in boxes]
        # Scale the active rows down to recover short integer certificates
        cert=solve(m)
        if cert:return [cert]
        H=np.array(m,float)
        if min(np.max(abs(H),axis=1))==0:return
        H/=np.max(abs(H),axis=1,keepdims=True)
        res=linprog([0]*dim+[-1],A_ub=np.c_[-H,np.ones(len(H))],b_ub=np.zeros(len(H)),A_eq=[[1]*dim+[0]],b_eq=[1],bounds=(0,None),method='highs')
        if not res.success:return
        delta=res.x[:dim]
        errors=[np.max(np.array(x,float)@delta) if len(x)>1 else float('inf') for x in boxes]
        if min(errors)>-1e-10*2**512:return
        j=np.argmin(errors).item()
        original=boxes[j];n=len(original)
        if n<2:return
        half=n//2
        boxes[j]=original[:half];left=dfs(boxes)
        if not left:return
        boxes[j]=original[half:];right=dfs(boxes)
        boxes[j]=original
        if right:return [j,left,right]
    return dfs(C)


def certify(w,l,h,mode,budget):
    full=mode.startswith('full')
    symmetric=mode.startswith("mirror")
    A=(mirror if symmetric else row6 if full else extended)(w,l,h,scale,mode)
    if not A:return None
    out=[];b=[budget]
    for sign in product([-1,1],repeat=3 if symmetric else 5):
        t=split2(A,sign+(1,) if full else sign,b)
        if not t:return None
        out.append(t)
    return ['new',mode,out]


def search(w,l,h,plan,depth,steps):
    a,b,c,x,y,z=first(w)
    cl=w.endswith('6543210')
    if plan=='block' and not cl:raise ValueError('block requires suffix 6543210')
    seq=([27,20] if plan=='block' else [27])*depth
    if plan=='split':
        key=(0,20,27) if cl else (x,b,y)
        seq=seq[:1]+[key]+seq[1:]
    def visit(l,h,d):
        if d and not kernel('factors')(w.encode(),l,h,steps):return []
        if d==len(seq):
            modes=['mirror6','full6','fullpaired','fullfive'] if cl else ['mirror','center','triple']
            for mode in modes:
                t=certify(w,l,h,mode,500)
                if t:return t
            end=20 if plan=='block' else 27
            p=[0,end,0]
            m=list(mixed(w,l,h,scale,*p))
            co,_=contradiction(m,end)
            if co:return ['proj',p,co]
            return None
        k=seq[d]
        if type(k)==tuple:
            q=offset(k);v=(l[q]+h[q])//2
            if not l[q]<v<h[q]:return
            hl=ARRAY.from_buffer_copy(h);hl[q]=v
            lr=ARRAY.from_buffer_copy(l);lr[q]=v
            left=visit(l,hl,d+1)
            if left is None:return
            right=visit(lr,h,d+1)
            if right is not None:return [k,v,left,right]
            return None
        p=[0,k,0]
        m=list(mixed(w,l,h,scale,*p))
        co,t=bounds(m,keyset(w,k,1),0,k,l,h,p)
        if t:return t
        for key,sg,v,_ in co:
            q=offset(key)
            if sg>0:l[q]=max(l[q],v)
            else:h[q]=min(h[q],v)
        if any(l[offset(r[0])]>h[offset(r[0])] for r in co):return ['projcut',[p,co],[]]
        r=visit(l,h,d+1)
        if r is not None:return ['projcut',[p,co],r]
    return visit(l,h,0)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    ap=argparse.ArgumentParser()
    ap.add_argument('word')
    ap.add_argument('--plan',choices=['whole','block','split'],default='whole')
    ap.add_argument('--initial',type=int,default=10)
    ap.add_argument('--passes',type=int,default=2)
    ap.add_argument('--rounds',type=int,default=4)
    ap.add_argument('--seeds',action='store_true',help='Use verified initial three-point restrictions for this word, if recorded')
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    w=args.word
    if w not in read_set('input.txt.gz'):ap.error('Specify a canonical word from the stage 82 remainder')
    assert 1<=args.initial<=64 and 1<=args.passes<=64 and 1<=args.rounds<=64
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
    if kernel('factors')(w.encode(),l,h,args.initial):
        tree=search(w,l,h,args.plan,args.rounds,args.passes)
    else:tree=[]
    if tree is None:print('No certificate within search limits')
    else:
        data=[seeds,[args.initial,args.passes],'factors',tree]
        print(w,dict(check(w,data)))
        if args.output:
            with args.output.open('xb') as f:f.write(gzip.compress(json.dumps({w:data}).encode(),mtime=0))
