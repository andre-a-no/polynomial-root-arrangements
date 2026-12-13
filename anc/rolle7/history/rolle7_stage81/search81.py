"""Optional floating-point search. Only the exact verifier can accept a proof."""
import argparse,gzip,json
from pathlib import Path
from itertools import product
import numpy as np
from scipy.optimize import linprog
from verify81 import initial,offset,scale,KEYS,ARRAY,propagate,check,read_set
from controls80 import row6,extended
from mirror81 import mirror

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

def search(w,args):
    def visit(l,h,d):
        if not propagate(w,l,h,args.passes):return []
        t=certify(w,l,h,args.mode,args.budget)
        if t is not None or not d:return t
        key=args.axis
        q=offset(key)
        if h[q]-l[q]<=1:return None
        v=(l[q]+h[q])//2
        hl=ARRAY.from_buffer_copy(h);hl[q]=v
        lr=ARRAY.from_buffer_copy(l);lr[q]=v
        left=visit(l,hl,d-1)
        if left is None:return None
        right=visit(lr,h,d-1)
        if right is not None:return [key,v,left,right]
    l,h=initial(w)
    for k in KEYS:
        q=offset(k);l[q]*=scale//1024;h[q]*=scale//1024
    return visit(l,h,args.depth)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('word')
    ap.add_argument('--mode',choices=['center','triple','six','five','balanced','paired','full6','fullpaired','fullfive','mirror','mirror6'],default='mirror')
    ap.add_argument('--passes',type=int,default=10)
    ap.add_argument('--budget',type=int,default=300)
    ap.add_argument('--depth',type=int,default=0)
    ap.add_argument('--axis',type=int,nargs=3,default=[0,20,27])
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    w=args.word
    if w not in read_set('input.txt.gz'):ap.error('Specify a canonical word from the stage 80 remainder')
    if args.mode in ('five','fullfive','full6') and [i for i,d in enumerate(w) if d=='4'][1]>w.index('6'):
        ap.error('The second fourth-derivative root must precede the sixth-derivative root in this mode')
    assert args.depth>=0 and 1<=args.passes<=64 and args.budget>0
    tree=search(w,args)
    if tree is None:print('No certificate within search limits')
    else:
        data=[[],[args.passes,args.passes],'factors',tree]
        print(w,dict(check(w,data)))
        if args.output:
            with args.output.open('xb') as f:f.write(gzip.compress(json.dumps({w:data}).encode(),mtime=0))
