from base52 import *
from regional52 import matrices,inherit,CLUSTERS
from dynamic import rules
from cover49 import allowed
from farkas52 import prove
from harmonic52 import gap
from itertools import product
from concurrent.futures import ProcessPoolExecutor
import numpy as np
def cases(w,A):
    reg,old,db=inherit();ks=rules(w,reg);l=allowed(w,ks[-2],db,old,False);r=allowed(w[::-1],ks[-1],db,old,False)
    q=[i for i,c in enumerate(w) if c=='1'];v=gap(q[0],q[5]);branches=[]
    for (a,n),k in zip(CLUSTERS,ks):
        b=a+n-1
        if k and 0<a and b<5:branches.append([(k-1)*gap(q[a],q[b])-gap(q[a],q[a-1]),(k-1)*gap(q[a],q[b])-gap(q[b],q[b+1])])
    if len(l)*len(r)*(2**len(branches))==1:return []
    out=[]
    for (a,b),(c,d),rows in product(l,r,product(*branches)):
        L=65536*gap(q[0],q[4]);R=65536*gap(q[1],q[5])
        rr=[L-a*v,b*v-L,R-c*v,d*v-R,*rows];rr=[s//np.gcd.reduce(abs(s)) for s in rr if s.min()<0]
        out.append(np.unique(np.vstack([A,*rr]),axis=0))
    return out
def worker(args):
    j,ws=args;f=P/'cases'/f'{j:02}.jsonl'
    with f.open('w')as h:
        for w in ws:
            A,E=matrices(w);allcases=cases(w,A)
            if not allcases:continue
            pp=[]
            for B in allcases:
                q=prove(B,E)
                if not q:break
                pp.append(q)
            print(json.dumps([w,pp if len(pp)==len(allcases) else None],separators=(',',':')),file=h)
if __name__=='__main__':
    inherit();ws=words();(P/'cases').mkdir(exist_ok=True)
    with ProcessPoolExecutor(3) as pool:list(pool.map(worker,[(i,ws[i::16]) for i in range(16)]))
    (P/'cases.done').touch()
