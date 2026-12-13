"""Linear moment inequalities at one extremum, applied to all derivative layers."""
import numpy as np
from pathlib import Path
from scipy.optimize import linprog
from concurrent.futures import ProcessPoolExecutor
from verify_lp49 import matrices
from itertools import combinations
def extra(w):
    rows=[]
    for d in range(6):
        x=[i for i,c in enumerate(w) if int(c)==d];y=[i for i,c in enumerate(w) if int(c)==d+1]
        sign=[0 if i in x else (-1)**sum(j>i for j in x) for i in range(28)]
        for j,k in enumerate(y):
            L=j;R=len(y)-1-j
            a0=y[j-1] if j else 0
            b0=y[j+1] if j+1<len(y) else 27
            for a in range(a0,k):
                for b in range(k+1,b0+1):
                    pa,pb=sign[a],sign[b]
                    if pa==pb!=0:continue
                    sense=(pb-pa)*(-1)**R
                    # theta <= upper mean if H(b)-H(a) is positive after parity, etc.
                    if sense>=0:
                        den=L+int(b in y)+2;num=L+1
                        row=np.zeros(27,dtype=np.int64);row[a:k]=num-den;row[k:b]=num;rows.append(row)
                    if sense<=0:
                        den=int(a in y)+R+2;num=int(a in y)+1
                        row=np.zeros(27,dtype=np.int64);row[a:k]=den-num;row[k:b]=-num;rows.append(row)
    A=np.array(rows);A=A[np.min(A,axis=1)<0]
    return np.unique(A//np.gcd.reduce(np.abs(A),axis=1)[:,None],axis=0)
def get(w):
 A,E=matrices(w)
 return np.unique(np.vstack((A,extra(w))),axis=0),E
def check(w):
 A,E=get(w)
 res=linprog(np.zeros(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
 return w if res.status==2 else None
if __name__=='__main__':
 P=Path(__file__).resolve().parent
 with ProcessPoolExecutor(4) as pool, (P/'marker_hits.txt').open('w') as f:
    for w in pool.map(check,(P/'base.txt').read_text().split(),chunksize=12):
        if w: print(w,file=f,flush=True)
