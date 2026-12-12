"""Linear necessary conditions for all 28 real zeros. Variables are the 27 consecutive gaps."""
import numpy as np
from scipy.optimize import linprog
from functools import lru_cache
import itertools, math
from pathlib import Path
from collections import Counter
@lru_cache(maxsize=64)
def templates(depth):
 n=7-depth
 rows=[];eq=[]
 def make():
    return np.zeros((7,7),dtype=np.int64)
 # Equal centroid, written for adjacent layers.
 v=make();v[depth,:n]=n-1;v[depth+1,:n-1]=-n;eq.append(v)
 for j in range(n-1):
    for flip in [False,True]:
        count=j+1 if not flip else n-1-j
        for c in sorted({tuple([0]*(count-h)+[1]*h) for h in range(1,count+1)}|{tuple([0]*(count-h)+[1]*(h-1)+[q]) for h in range(2,count+1) for q in (2,4,8)}):
            # Lower bound for each left block; reflected version bounds the right instead.
            B=n-count;A=sum(c)**2
            v=make();v[depth+1,j]=A+B*sum(x*x for x in c)
            if not flip:
                v[depth,j+1]-=A
                for h,x in enumerate(c):v[depth,h]-=B*x*x
            else:
                v[depth,j]-=A
                for h,x in enumerate(c):v[depth,n-1-h]-=B*x*x
                v=-v
            rows.append(v)
 return rows,eq
def raw_rows(w):
 # All inequalities are positive linear combinations of consecutive gaps.
 pos=[[i for i,c in enumerate(w) if int(c)==d] for d in range(7)]
 ordered=[(int(c),w[:i].count(c)) for i,c in enumerate(w)]
 allrows=[];eq=[]
 for d in range(6):
    a,e=templates(d);allrows.extend(a);eq.extend(e)
 # Single critical point between two opposite signs at markers of P'.
 ids=[i for i,c in enumerate(w) if c!='0'];crit=pos[1]
 for ii,a in enumerate(ids):
    for b in ids[ii+1:]:
        if w[a:b].count('0')%2==0:continue
        middle=[(j,k) for j,k in enumerate(crit) if a<k<b]
        if len(middle)!=1:continue
        j,k=middle[0]
        # weight for five noninterior factors is between the limiting beta distributions.
        left=j;right=5-j;fixedLeft=int(a in crit);fixedRight=int(b in crit)
        positiveAtB=w[b:].count('0')%2==0
        needBelow=(positiveAtB==(right%2==0))
        num,den=(left+1,left+fixedRight+2) if needBelow else (fixedLeft+1,fixedLeft+right+2)
        v=np.zeros((7,7),dtype=np.int64)
        v[ordered[a]]+=den-num;v[ordered[b]]+=num;v[ordered[k]]-=den
        allrows.append(v if needBelow else -v)
 def gaps(rs):
    A=np.stack(rs);v=A[:,[x[0] for x in ordered],[x[1] for x in ordered]]
    return np.ascontiguousarray(np.cumsum(v[:,::-1],axis=1)[:,-2::-1])
 return gaps(allrows),gaps(eq)
def system(w):
 A,E=raw_rows(w)
 # Rows with nonnegative gap coefficients are automatic, including tautologies.
 A=np.unique(A[np.min(A,axis=1)<0],axis=0)
 return A,E
def primal(A,E):
 return linprog(np.ones(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
if __name__=='__main__':
 import sys
 words=Path(sys.argv[1]).read_text().split();out=Path(sys.argv[2])
 with out.open('w') as f:
    for i,w in enumerate(words):
        A,E=system(w);res=primal(A,E)
        if res.status==2:print(w,file=f,flush=True)
        if i%500==499:print('linear screening',i+1,flush=True)
