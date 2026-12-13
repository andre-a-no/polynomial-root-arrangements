"""Simultaneous root brackets and normalized monic coefficients, with exact affine proofs."""
from base57 import *
from support50 import full_rows
from descartes55 import interval
from math import comb,gcd
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize._highspy import _core as core
from scipy.sparse import csr_matrix
import numpy as np
Q=128
B=(3,10,33,126,531)
NV=33
UNIT=1<<200
MULT=1<<32
def var(i):
    row=[0]*(NV+1);row[i]=1;return row
def combrow(*terms):
    z=[0]*(NV+1)
    for k,row in terms:
        for i,v in enumerate(row):z[i]+=k*v
    return z
def norm(row):
    d=gcd(*row)
    return tuple(int(q)//d for q in row) if d else tuple(row)
def roots(w,n):return [i for i,s in enumerate(w) if int(s)==7-n]
@lru_cache(maxsize=6000)
def start(w):
    A,E=full_rows(w);r=[]
    def record(a):r.append(norm([-int(a[0]),*(int(x)-int(y) for x,y in zip(a,a[1:])),int(a[-1]),0,0,0,0,0,0]))
    for a in A:record(a)
    for a in E:record(a);record(-a)
    for i in range(27):r.append(norm(combrow((1,var(i+1)),(-1,var(i)))))
    anchors=sorted((i,t) for i,t in [(w.index('6'),0),(w.index('5'),-1),(w.rindex('5'),1)])
    for i,t in anchors:
        z=var(i);z[-1]=-t;r.extend([tuple(z),tuple(-a for a in z)])
    # Bernstein controls of every derivative between normalized physical anchors.
    for j,(a,x) in enumerate(anchors):
        for b,y in anchors[j+1:]:
            signs=interval(w,a,b)
            for d,cs in enumerate(signs):
                n=7-d
                for k,s in enumerate(cs):
                    if abs(s)!=1:continue
                    rows=bern(n,k,x,y);r.append(norm([s*c for c in rows]))
    return tuple(dict.fromkeys(r))
def bern(n,k,x,y):
    # Coefficient in the Bernstein basis of the monic degree-n derivative on [x,y].
    z=[0]*(NV+1)
    for j in [0,*range(2,n+1)]:
        k0=n-j
        t=sum(comb(k,h)*comb(n-k,k0-h)*y**h*x**(k0-h) for h in range(max(0,k0-(n-k)),min(k,k0)+1))
        if j==0:z[-1]+=t
        elif j==2:z[-1]-=t
        else:z[28+j-3]+=t*B[j-3]
    return z
def globals57(w):
    mags=[6-int(c) for c in w]+[1]*5
    return [-k for k in mags],mags
def initial(w):
    l,u=globals57(w);l=[i*Q for i in l[:28]];u=[i*Q for i in u[:28]]
    for i,v in [(w.index('6'),0),(w.index('5'),-Q),(w.rindex('5'),Q)]:l[i]=u[i]=v
    return l,u
@lru_cache(maxsize=4096)
def val(n,t):
    # Q^n times the monic derivative evaluated at t/Q.
    z=[0]*(NV+1);z[-1]=t**n-comb(n,2)*t**(n-2)*Q**2
    for j in range(3,n+1):z[28+j-3]=comb(n,j)*B[j-3]*t**(n-j)*Q**j
    return z
def product_bound(ends):
    l=h=1
    for a,b in ends:
        x=(l*a,l*b,h*a,h*b);l=min(x);h=max(x)
    return l,h
def envelopes(w,l,u):
    rows=[]
    for n in range(3,8):
        rr=roots(w,n)
        for i in rr:
            lo,hi=l[i],u[i]
            if lo>hi:raise ValueError('inverted interval')
            probes={lo,hi,(lo+hi)//2,-Q,0,Q}
            for t in sorted(probes):
                L,U=product_bound((t-u[j],t-l[j]) for j in rr if j!=i)
                f=val(n,t)
                # Lower and upper chords for product (t - Q*X_i) times a factor in [L,U].
                if t>=hi or t<=lo:
                    a,b=(L,U) if t>=hi else (U,L)
                    for sg,c in [(1,a),(-1,b)]:
                        z=[sg*j for j in f];z[i]+=sg*c*Q;z[-1]-=sg*c*t
                        rows.append(norm(z))
                else:
                    for sg,c,d in [(1,L,U),(-1,U,L)]:
                        y0=c*(t-lo);y1=d*(t-hi);dx=hi-lo
                        z=[sg*dx*j for j in f];z[i]-=sg*(y1-y0)*Q;z[-1]-=sg*(hi*y0-lo*y1)
                        rows.append(norm(z))
    return rows
class Data:
    def __init__(self,w,rows):
        self.rows=list(dict.fromkeys(r for r in rows if any(r)))
        self.maxima=[max(map(abs,r)) for r in self.rows];self.box=globals57(w)
    def exact(self,cost,pr):
        z=[v*UNIT for v in cost];seen=set()
        for i,mu in pr:
            assert type(i)==type(mu)==int and 0<=i<len(self.rows) and i not in seen and mu>0;seen.add(i)
            a=mu*UNIT//(self.maxima[i]*MULT)
            for k,v in enumerate(self.rows[i]):
                if v:z[k]-=a*v
        lo,hi=self.box
        return z[-1]+sum(a*(l if a>=0 else h) for a,l,h in zip(z[:-1],lo,hi))
    def solver(self):
        rr=self.rows;sc=self.maxima;lo,hi=self.box
        mat=np.array([[a/d for a in r[:-1]]+[1.] for d,r in zip(sc,rr)]);sm=csr_matrix(mat)
        h=core.HighsLp();h.num_col_=NV+1;h.num_row_=len(rr);h.col_lower_=list(map(float,lo))+[0.]
        h.col_upper_=list(map(float,hi))+[1.e20];h.col_cost_=[0.]*NV+[1.]
        h.row_lower_=[-r[-1]/d for r,d in zip(rr,sc)];h.row_upper_=[1.e30]*len(rr)
        a=h.a_matrix_;a.format_=core.MatrixFormat.kRowwise;a.start_=sm.indptr;a.index_=sm.indices;a.value_=sm.data
        opt=core._Highs();opt.setOptionValue('output_flag',False);opt.setOptionValue('threads',1);opt.setOptionValue('solver','simplex');opt.passModel(h);return opt
def dual(opt):
    return [[i,int(round(MULT*a))] for i,a in enumerate(opt.getSolution().row_dual) if a>1/MULT]
def calc(w,cap):
    lo,hi=initial(w);hist=[];extra=[];ix=np.arange(NV+1,dtype=np.int32);init=list(start(w))
    for stage in range(cap):
        if stage:extra.extend(envelopes(w,lo,hi))
        data=Data(w,init+extra);lp=data.solver();lp.run()
        if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:return None
        if lp.getObjectiveValue()>1.e-10:
            f=dual(lp)
            if data.exact([0]*(NV+1),f)>0:return [hist,f]
            return None
        lp.changeColBounds(NV,0.,0.);ol=lo.copy();oh=hi.copy();steps=[]
        for i in range(28):
            if ol[i]==oh[i]:continue
            for sign in [1,-1]:
                v=np.zeros(NV+1);v[i]=sign;lp.changeColsCost(NV+1,ix,v);lp.run()
                if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
                old=lo[i] if sign>0 else -hi[i]
                if int(np.floor(lp.getObjectiveValue()*Q+1.e-7))<=old:continue
                c=var(i);c[i]=sign;p=dual(lp);value=Q*data.exact(c,p)//UNIT
                if value>old:
                    steps.append([i,sign,value,p])
                    if sign>0:lo[i]=value
                    else:hi[i]=-value
        if any(a>b for a,b in zip(lo,hi)):return [hist+[steps],None]
        if not steps:return None
        hist.append(steps)
    return None
def check(w,proof):
    hist,last=proof;lo,hi=initial(w);extra=[];init=list(start(w));count=0
    for stage,s in enumerate([*hist,None]):
        if any(a>b for a,b in zip(lo,hi)):
            assert stage==len(hist) and last is None;return count
        if stage:extra.extend(envelopes(w,lo,hi))
        data=Data(w,init+extra)
        if s is None:
            assert last is not None and data.exact([0]*(NV+1),last)>0;return count+1
        for i,sign,value,ds in s:
            assert type(i)==type(sign)==type(value)==int and 0<=i<28 and sign in (1,-1);c=var(i);c[i]=sign
            assert value<=Q*data.exact(c,ds)//UNIT
            if sign>0:lo[i]=max(lo[i],value)
            else:hi[i]=min(hi[i],-value)
            count+=1
def job(args):
    j,ws,cap,d=args
    with (d/f'{j}.hits').open('w')as f:
        for w in ws:
            proof=calc(w,cap)
            if proof:print(json.dumps([w,'u',proof],separators=(',',':')),file=f,flush=True)
def main():
    from project57 import ordered
    name,N,cap,workers=sys.argv[1:];ws=ordered()[:int(N)];d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(i,ws[i:i+4],int(cap),d) for i in range(0,len(ws),4)]
    with ProcessPoolExecutor(int(workers)) as pool:
        for j,_ in enumerate(pool.map(job,jobs)):
            if (j+1)%5==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'rounds':int(cap),'grid':Q}))
if __name__=='__main__':main()
