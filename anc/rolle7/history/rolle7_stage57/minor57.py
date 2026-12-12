"""Simultaneous necessary root inequalities for a polynomial and its one-root quotients."""
from base57 import *
from strong57 import matrix
from project57 import checkdual,ordered
from moment56 import Rows,prove
from verify_lp49 import layer_rows
from math import gcd,isqrt
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from functools import lru_cache
import numpy as np
@lru_cache(1)
def catalogue():
    qs=[r['tail'] for r in csv.DictReader((PARENT/'results/derivative_families.tsv').open(),delimiter='\t')]
    p=np.zeros((len(qs),7,8),int);mask=np.full((len(qs),64),-1,int)
    for k,q in enumerate(qs):
        tt=0;z=[0]*7;mask[k,tt]=0
        for i,c in enumerate(map(int,q)):
            p[k,c,z[c]]=i;z[c]+=1;tt^=1<<c;assert mask[k,tt]<0;mask[k,tt]=i+1
    return qs,p,mask
def possible(w,r):
    qs,pos,masks=catalogue();count=[0]*7;idx=w.find('0');anchor=[i for i,c in enumerate(w) if c=='0'][r]
    j=np.zeros(len(qs),int);valid=np.ones(len(qs),bool)
    for i,c in enumerate(map(int,w)):
        k=count[c];lo=j.copy();hi=np.full(len(qs),21,int)
        def nroots(a,k):
            if k<0 or k>6-a:hi[:]=-1;return
            if k:np.maximum(lo,pos[:,a,k-1]+1,out=lo)
            if k<6-a:np.minimum(hi,pos[:,a,k],out=hi)
        z=count[0]-int(anchor<i);nroots(0,z)
        if c:nroots(c,k);nroots(c-1,k+int(i<anchor))
        elif i!=anchor:np.maximum(lo,pos[:,0,z],out=lo);np.minimum(hi,pos[:,0,z],out=hi)
        else:
            p=sum((count[a+1]%2)<<a for a in range(6))
            np.maximum(lo,masks[:,p],out=lo);np.minimum(hi,masks[:,p],out=hi)
        valid&=lo<=hi;j=lo+int(not c and i!=anchor);count[c]+=1
    return [qs[i] for i in np.flatnonzero(valid)]
@lru_cache(8)
def core_layer(n):
    rows,eqs=layer_rows();ix=sum(range(n+1,8));end=ix+2*n-1
    use=[r[ix:end] for r in rows if not any(r[:ix]) and not any(r[end:]) and any(r[ix:ix+n]) and any(r[ix+n:end])]
    return np.array(use,dtype=np.int64)
def sides(w):
    return [[i for i,c in enumerate(w) if int(c)==j] for j in range(7)]
def extrap(x):return np.array(x,dtype=np.int64)
def safeceil(a,b):
    v=isqrt(a//b);return v if v*v*b==a else v+1
class System:
    def __init__(self,w,choices):
        self.w=w;self.choices=choices;self.n=27+15*len(choices);N=self.n;self.data={};self.vec=np.eye(N,dtype=np.int64)
        self.P=[np.zeros(N,dtype=np.int64),*np.cumsum(self.vec[:27],axis=0)]
        a,e=matrix(w)
        for z in a:self.add(np.pad(z,(0,N-27)))
        for z in e:self.eq(np.pad(z,(0,N-27)))
        self.layers=sides(w);self.allq={}
        for j,(r,q) in enumerate(choices):self.build(r,q,27+j*15)
        ranks=sorted(self.allq)
        for a,b in zip(ranks,ranks[1:]):
            # Removing the smaller root increases every order statistic, also after differentiation.
            for d in range(1,6):
                for i,j in zip(self.allq[a][d],self.allq[b][d]):self.add(i-j)
    def add(self,r,strict=False):
        g=int(np.gcd.reduce(abs(r)))
        if not g:return
        r=r//g;key=r.tobytes()
        if key in self.data:
            if strict:self.data[key]=(r,True)
        else:self.data[key]=(r,strict)
    def eq(self,r):self.add(r);self.add(-r)
    def constrain(self,x,y):
        n=len(x);assert len(y)==n-1
        self.eq((n-1)*sum(x)-n*sum(y))
        for r in core_layer(n)@np.array([*x,*y]):self.add(r)
    def build(self,r,q,off):
        ix=self.layers;P=self.P;xpos=ix[0][r];r0=P[xpos];Xs=[[P[j] for j in ix[0] if j!=xpos]]
        for d in range(1,6):
            ys=[self.vec[off+j] for j in range(6-d)];off+=6-d;Xs.append(ys)
            self.constrain(Xs[-2],ys)
            for k,y in enumerate(ys):
                self.add(y-P[ix[d][k]],True);self.add(P[ix[d][k+1]]-y,True)
        self.allq[r]=Xs
        for d in range(1,7):
            x=Xs[d-1];ys=ix[d];k=sum(j<xpos for j in ys)
            xx=[*x[:k],*([r0]*d),*x[k:]];yy=[*(P[j] for j in ys[:k]),*([r0]*(d-1)),*(P[j] for j in ys[k:])]
            self.constrain(xx,yy)
            for j,y in enumerate(yy):
                self.add(y-xx[j]);self.add(xx[j+1]-y)
        # Exact discriminant of the last quadratic of the quotient gives a circle in normalized coordinates.
        mid=P[ix[6][0]];R=P[ix[5][1]]-mid;s=r0-mid;h2=Xs[4][1]-Xs[4][0]
        for f in range(-10,11):
            g=8;den=64
            v=safeceil(den**2*(180*f*f+7*g*g),5)
            self.add(2*v*R-2*den*f*s-den*g*h2)
        # The lower chord of sqrt(7/180)*sqrt(36-s^2) on a known interval.
        Q=128;lo,hi=-6*Q,6*Q
        if xpos<ix[5][0]:hi=-Q
        elif xpos<ix[6][0]:lo,hi=-Q,0
        elif xpos<ix[5][1]:lo,hi=0,Q
        else:lo=Q
        if r>0:lo=max(lo,-safeceil(6*(6-r)*Q**2,r+1))
        if r<6:hi=min(hi,safeceil(6*r*Q**2,7-r))
        def height(t):return isqrt(7*(36*Q*Q-t*t)//180)
        a,b=height(lo),height(hi)
        self.add(Q*(hi-lo)*h2-2*(b-a)*Q*s-2*(a*hi-b*lo)*R)
        if q:
            qx=[];nn=[0]*6
            for t in map(int,q):qx.append(Xs[t][nn[t]]);nn[t]+=1
            for a,b in zip(qx,qx[1:]):self.add(b-a,True)
            # One-critical-point integral inequalities valid inside the strict quotient word.
            for t in range(5):
                rt=[i for i,c in enumerate(q) if int(c)==t];ct=[i for i,c in enumerate(q) if int(c)==t+1]
                sign=[0 if i in rt else (-1)**sum(j>i for j in rt) for i in range(21)]
                for a,b in combinations(range(21),2):
                    cmp=sign[b]-sign[a]
                    if not cmp and sign[a]:continue
                    midpts=[j for j in ct if a<j<b]
                    if len(midpts)!=1:continue
                    k=midpts[0];L=sum(j<=a for j in ct);R0=sum(j>=b for j in ct);sg=cmp*(-1)**R0
                    for sig,num,den in [(1,L+1,L+int(b in ct)+2),(-1,1+int(a in ct),int(a in ct)+R0+2)]:
                        if sig*sg>=0:self.add(sig*((den-num)*qx[a]+num*qx[b]-den*qx[k]))
    def rows(self):
        rr=Rows(self.n)
        for i,(r,strict) in enumerate(self.data.values()):
            ids=np.flatnonzero(r);rr.add((i,),list(map(int,ids)),list(map(int,r[ids])),strict)
        return rr
def search(w,rankcounts,maxcases):
    order=np.argsort(rankcounts);r=int(order[0])
    # First try all seven quotients jointly, without choosing their words.
    # For larger systems, combine only three ranks, leaving the full case search smaller.
    selected=sorted(set([r,int(order[1]),int(order[2])]))
    ch=[(t,None) for t in selected];dual=prove(System(w,ch).rows())
    if dual:return ['all',selected,dual]
    if rankcounts[r]>maxcases:return
    qs=possible(w,r);assert len(qs)==rankcounts[r];ledger=[]
    for q in qs:
        choices=[(r,q)];dual=prove(System(w,choices).rows())
        if not dual:return
        ledger.append([q,dual])
    return ['deletion',r,ledger]
def verify(w,p):
    mode,r,rows=p
    if mode=='all':
        assert len(set(r))==len(r) and all(0<=i<7 for i in r)
        return checkdual(System(w,[(i,None) for i in r]).rows(),rows)
    assert mode=='deletion' and 0<=r<7 and [q for q,pr in rows]==possible(w,r)
    return sum(checkdual(System(w,[(r,q)]).rows(),pr) for q,pr in rows)+1
def job(arg):
    j,lines,cap,d=arg
    with (d/f'{j}.hits').open('w')as f:
        for w,cts in lines:
            p=search(w,cts,cap)
            if p:print(json.dumps([w,'d',p],separators=(',',':')),file=f,flush=True)
def main():
    name,N,cap,workers=sys.argv[1:];rows=[(z[0],list(map(int,z[1:]))) for l in (WORK/'deletion/counts').read_text().splitlines() for z in [l.split()]]
    ws=sorted(rows,key=lambda a:(min(a[1]),hashlib.sha256(a[0].encode()).digest()))[:int(N)]
    from strong57 import inputs
    from regional52 import inherit
    inputs();inherit();d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(i,ws[i:i+5],int(cap),d) for i in range(0,len(ws),5)]
    with ProcessPoolExecutor(int(workers))as pool:
        for j,_ in enumerate(pool.map(job,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'case_limit':int(cap)}))
if __name__=='__main__':main()
