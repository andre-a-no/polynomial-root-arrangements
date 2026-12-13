"""Logarithmic derivative equations as chains of parallel sums of positive distances."""
from base57 import *
from strong57 import matrix
from project57 import checkdual,ordered
from moment56 import Rows,prove
from scipy.optimize._highspy import _core as core
from scipy.sparse import csr_matrix
from concurrent.futures import ProcessPoolExecutor
from itertools import chain
from math import gcd
import numpy as np
Q=64
T=2**20
MULT=2**32
UNIT=2**110
class Chain:
    def __init__(self,w,reverse=False):
        A,E=matrix(w);chain_ops=[];equal=[];self.n=27+sum((n-1)*(n-2) for n in range(2,8));N=self.n
        self.S=np.r_[np.ones(27,dtype=np.int64),np.zeros(N-27,dtype=np.int64)];self.rows=[];self.seen=set()
        def gap(a,b):
            r=np.zeros(N,np.int64);r[min(a,b):max(a,b)]=1;return r
        for a in A:self.add(np.pad(a,(0,N-27)))
        for e in E:
            a=np.pad(e,(0,N-27));self.add(a);self.add(-a)
        off=27
        for n in range(2,8):
            x=[i for i,c in enumerate(w) if int(c)==7-n];ys=[i for i,c in enumerate(w) if int(c)==8-n]
            for j,y in enumerate(ys):
                pair=[]
                for seq in [x[:j+1][::-1],x[j+1:]]:
                    order=seq[::-1] if reverse else seq
                    current=gap(y,order[0])
                    for k,nxt in enumerate(order[1:],start=1):
                        z=np.zeros(N,np.int64);z[off]=1;off+=1;h=gap(y,nxt);chain_ops.append((current,h,z,k));current=z
                    pair.append(current)
                equal.append(pair[0]-pair[1])
        assert off==N;self.ops=chain_ops;self.reverse=reverse
        for a in equal:self.add(a);self.add(-a)
        self.ranges=[]
        for a,b,z,k in self.ops:
            high=Q if reverse else (Q+k)//(k+1);self.ranges.append((0,high,0,0))
            self.add(a-z);self.add(b-z);self.chord(a,b,z,0,high,0);self.tangents(a,b,z,0,high)
    def add(self,r):
        g=int(np.gcd.reduce(abs(r)))
        if not g:return
        r=r//g;p=r.tobytes()
        if p not in self.seen:self.seen.add(p);self.rows.append(r)
    def chord(self,a,b,z,l,h,err):
        self.add(T*(Q**2*z-Q*(Q-l-h)*a-l*h*(a+b))+Q**2*err*self.S)
    def tangents(self,a,b,z,l,h):
        for j in sorted({l,h,(l+h)//2,(3*l+h)//4,(l+3*h)//4}):
            self.add((Q-j)**2*a+j*j*b-Q**2*z)
    def update(self,news):
        for i,l,h,e,f in news:
            self.ranges[i]=(l,h,e,f)
            a,b,z,_=self.ops[i];self.chord(a,b,z,l,h,max(e,f));self.tangents(a,b,z,l,h)
    def dual_rows(self):
        D=Rows(self.n)
        for i,r in enumerate(self.rows):
            ix=np.flatnonzero(r);D.add((i,),list(map(int,ix)),list(map(int,r[ix])),False)
        return D
    def check_bound(self,M,sc,i,sg,value,err,proof):
        a,b,z,_=self.ops[i];u=sg*a;den=a+b
        # sg*a >= value/Q*(a+b)-err/T*S; variables are positive and individually <= S.
        rem=[UNIT*(Q*int(x)-int(value)*int(y)) for x,y in zip(u,den)];used=set()
        for row,k in proof:
            assert 0<=row<len(M) and row not in used and type(k)==int and k>0;used.add(row)
            c=k*(UNIT*Q)//(MULT*int(sc[row]))
            for v in np.flatnonzero(M[row]):rem[v]-=int(M[row,v])*c
        return sum(max(0,-v) for v in rem)*T<=int(err)*UNIT*Q
    def phase(self):
        M=np.array(self.rows);sc=np.max(abs(M),axis=1);N=self.n;norm=self.S;arr=csr_matrix(np.vstack((M/sc[:,None],norm)))
        h=core.HighsLp();h.num_col_=N;h.num_row_=len(M)+1;h.col_lower_=[0.]*N;h.col_upper_=[1.e30]*N;h.col_cost_=[0.]*N
        h.row_lower_=[0.]*len(M)+[1.];h.row_upper_=[1.e30]*len(M)+[1.]
        m=h.a_matrix_;m.format_=core.MatrixFormat.kRowwise;m.start_=arr.indptr;m.index_=arr.indices;m.value_=arr.data
        opt=core._Highs();opt.setOptionValue('output_flag',False);opt.setOptionValue('threads',1);opt.setOptionValue('solver','simplex');opt.setOptionValue('time_limit',1.);opt.passModel(h);ix=np.arange(N,dtype=np.int32)
        new=[];evidence=[]
        for i,(a,b,z,k) in enumerate(self.ops):
            A=a+b
            for v in np.flatnonzero(A!=norm):opt.changeCoeff(len(M),int(v),float(A[v]))
            norm=A;l,h,er,fr=self.ranges[i];changes=[]
            for sg in (1,-1):
                opt.changeColsCost(N,ix,(sg*a).astype(float));opt.run()
                if opt.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
                obj=opt.getObjectiveValue();v=min(Q if sg==1 else 0,int(np.floor(Q*obj+1.e-7)))
                if v<=(l if sg==1 else -h):continue
                sol=np.asarray(opt.getSolution().row_dual)[:-1];pr=[[int(j),int(round(MULT*sol[j]))] for j in np.flatnonzero(sol>1/MULT)]
                e=next((x for x in (0,1,16,128) if self.check_bound(M,sc,i,sg,v,x,pr)),None)
                if e is None:continue
                if sg==1:l,er=v,e
                else:h,fr=-v,e
                changes.append([sg,v,e,pr])
            if changes and l<=h:
                new.append([i,l,h,er,fr]);evidence.append([i,changes])
        return new,evidence
    def audit_phase(self,ev):
        M=np.array(self.rows);sc=np.max(abs(M),axis=1);news=[];used=set()
        for i,changes in ev:
            assert 0<=i<len(self.ops) and i not in used;used.add(i);l,h,e,f=self.ranges[i]
            for sg,v,err,p in changes:
                assert sg in (1,-1) and 0<=err<=128 and self.check_bound(M,sc,i,sg,v,err,p)
                if sg==1:l,e=v,err
                else:h,f=-v,err
            assert 0<=l<=h<=Q;news.append([i,l,h,e,f])
        self.update(news)
def search(w,cap,rev=False):
    net=Chain(w,rev);hist=[]
    for j in range(cap+1):
        dual=prove(net.dual_rows())
        if dual:return [rev,hist,dual]
        if j==cap:return
        cuts,proof=net.phase()
        if not cuts:return
        net.update(cuts);hist.append(proof)
def verify(w,p):
    rev,h,dual=p;net=Chain(w,rev)
    for rec in h:net.audit_phase(rec)
    return sum(len(x) for x in h)+checkdual(net.dual_rows(),dual)
def batch(arg):
    ws,j,cap,d=arg
    with (d/f'{j}.hits').open('w')as f:
        for w in ws:
            pr=search(w,cap)
            if pr:print(json.dumps([w,'z',pr],separators=(',',':')),file=f,flush=True)
def main():
    name,N,cap,workers=sys.argv[1:];ws=sorted(pending(),key=lambda w:hashlib.sha256(('parallel57'+w).encode()).digest())[:int(N)]
    from strong57 import inputs
    from regional52 import inherit
    inputs();inherit();d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(ws[i:i+4],i,int(cap),d) for i in range(0,len(ws),4)]
    with ProcessPoolExecutor(int(workers)) as pool:
        for j,_ in enumerate(pool.map(batch,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'rounds':int(cap),'grid':Q}))
if __name__=='__main__':main()
