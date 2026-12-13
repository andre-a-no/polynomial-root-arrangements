"""Affine Bernstein enclosures for polynomial values at the moving roots of another layer."""
from base61 import *
import marked57 as mk
import root57 as root
import moments60
from grid60 import grid
from math import comb,gcd
from functools import lru_cache
import numpy as np
from scipy.optimize._highspy import _core as core

SCALE=105
NV=33
def C(n,k):return comb(n,k) if 0<=k<=n else 0
@lru_cache(maxsize=24000)
def controls(q,l,h,n):
    # Bernstein coefficients at degree 7 of 105*q**7*H_n(u/q).
    # First five columns multiply normalized coefficients, last is constant.
    rows=[]
    for k in range(8):
        v=[0]*6
        for j in (0,*range(2,n+1)):
            r=n-j
            mono=sum(C(k,b)*C(7-k,r-b)*l**(r-b)*h**b for b in range(r+1))
            mag=C(n,j)*(SCALE//C(7,r))*q**(7-r)*mono
            if j<3:v[-1]+=mag*(1 if j==0 else -1)
            else:v[j-3]=mag*root.B[j-3]
        rows.append(tuple(v))
    return tuple(rows)
def dot(a,b):return sum(u*v for u,v in zip(a,b))
def point_range(v,l,h,q):
    return (q*v[-1]+sum(a*(b if a>=0 else c) for a,b,c in zip(v[:5],l,h)),
            q*v[-1]+sum(a*(c if a>=0 else b) for a,b,c in zip(v[:5],l,h)))
def mix(a,b,d,c):return [d*x-c*y for x,y in zip(a,b)]
def necessary(w,l,h,q):
    cl=l[28:];ch=h[28:];center=[a+b for a,b in zip(cl,ch)]+[2*q]
    rows=[]
    for i,letter in enumerate(w):
        low,high=l[i],h[i];t=(low+high)//2;own=7-int(letter)
        polys={n:controls(q,low,high,n) for n in range(1,8)}
        mid={n:controls(q,t,t,n)[0] for n in range(1,8)}
        # n*H_{n-1} is the derivative with respect to x.
        deriv={n:n*dot(mid[n-1],center) for n in range(2,8)}
        deriv[1]=2*q*SCALE*q**7
        for n in range(3,8):
            loV,hiV=1,1
            for j in root.roots(w,n):
                if j==i:loV=hiV=0;break
                ll,hh=(max(0,low-h[j]),high-l[j]) if i>j else (low-h[j],min(0,high-l[j]))
                if ll>hh:return [] # Other necessary rows already exclude this box.
                products=(loV*ll,loV*hh,hiV*ll,hiV*hh);loV=min(products);hiV=max(products)
            fac=SCALE*q**(7-n);loV*=fac;hiV*=fac
            options=[(1,0)]
            if n!=own and high>low and deriv[own]!=0:
                u=round_fraction(64*deriv[n],deriv[own])
                if u and abs(u)<=64*256:
                    g=gcd(64,u);options.append((64//g,u//g))
            for den,num in options:
                ref=mix(mid[n],mid[own],den,num)
                slope=round_fraction(den*deriv[n]-num*deriv[own],2*q)
                # slope approximates q times the derivative with respect to u=qx.
                lowers=[];uppers=[]
                for k in range(8):
                    raw=mix(polys[n][k],polys[own][k],den,num)
                    delta=[a-b for a,b in zip(raw,ref)]
                    a,b=point_range(delta,cl,ch,q)
                    correction=slope*((7-k)*low+k*high-7*t)
                    lowers.append(7*a-correction);uppers.append(7*b-correction)
                row=[0]*28+[7*q*v for v in ref];row[i]+=7*slope*q;row[-1]-=7*slope*t
                bottom=row.copy();bottom[-1]+=max(uppers)-7*q*den*loV
                top=[-v for v in row];top[-1]+=7*q*den*hiV-min(lowers)
                rows.extend((root.norm(bottom),root.norm(top)))
    return rows

def round_fraction(a,b):
    if b<0:a,b=-a,-b
    return (2*a+b)//(2*b)
def model(w,l,h,q,use):
    rows=mk.begin(w)+mk.restrict(w,l,h)
    if use:rows+=root.envelopes(w,l[:28],h[:28])+mk.sections(w,l[:28],h[:28])
    rows+=moments60.constraints(w,l,h)+necessary(w,l,h,q)
    return root.Data(w,rows)
def initial(w,q):
    l,h=root.initial(w)
    return l+[-q]*5,h+[q]*5
def iterate(w,l,h,q,use):
    data=model(w,l,h,q,use);lp=data.solver();lp.setOptionValue('time_limit',1.25);lp.run()
    if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:return 'stop',None
    if lp.getObjectiveValue()>1e-10:
        f=root.dual(lp)
        return ('finish',f) if data.exact([0]*(NV+1),f)>0 else ('stop',None)
    lp.changeColBounds(NV,0.,0.);ids=np.arange(NV+1,dtype=np.int32);steps=[]
    for i in range(NV):
        if l[i]==h[i]:continue
        for sign in (-1,1):
            cost=root.var(i);cost[i]=sign;lp.changeColsCost(NV+1,ids,np.array(cost,dtype=float));lp.run()
            if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            old=l[i] if sign>0 else -h[i]
            if lp.getObjectiveValue()*q<old+.99999:continue
            dual=root.dual(lp);value=q*data.exact(cost,dual)//root.UNIT
            if value>old:steps.append([i,sign,value,dual])
    return 'step',steps

def choose(w,l,h,variant):
    weights={0:.08,1:.27,2:1,3:.95,4:2.4,5:0,6:0}
    ws=[weights[int(c)] for c in w]+([3.4,2.4,1.1,.55,.3] if variant==0 else [1.,1.4,.8,.2,.1])
    i=max(range(NV),key=lambda j:ws[j]*(h[j]-l[j]))
    return i,(l[i]+h[i])//2
def search(w,q=1024,depth=5,rounds=6,sub=4,variant=0):
    def visit(l,h,d,first):
        history=[]
        for j in range(rounds if first else sub):
            use=not first or bool(j)
            s,p=iterate(w,l,h,q,use)
            if s=='finish':return [history,['F',use,p]]
            if s=='stop':return
            if not p:break
            history.append([use,p]);mk.upd(l,h,p)
            if any(a>b for a,b in zip(l,h)):return [history,['E']]
        if not d:return
        i,t=choose(w,l,h,variant)
        if not l[i]<t<h[i]:return
        l0=l.copy();h0=h.copy();h0[i]=t
        a=visit(l0,h0,d-1,False)
        if not a:return
        l0=l.copy();h0=h.copy();l0[i]=t
        b=visit(l0,h0,d-1,False)
        if b:return [history,['B',i,t,a,b]]
    with grid(q):
        cert=visit(*initial(w,q),depth,True)
        if cert:return [q,cert]
def replay(w,proof):
    q,tree=proof
    def visit(l,h,node):
        hist,last=node;ct=0
        for use,steps in hist:
            data=model(w,l,h,q,use)
            for i,s,value,ds in steps:
                assert type(i)==int and type(value)==int and 0<=i<NV and s in (-1,1)
                cost=root.var(i);cost[i]=s
                assert value<=q*data.exact(cost,ds)//root.UNIT;ct+=1
            mk.upd(l,h,steps)
        if last[0]=='E':assert any(a>b for a,b in zip(l,h))
        elif last[0]=='F':assert model(w,l,h,q,last[1]).exact([0]*(NV+1),last[2])>0
        else:
            tag,i,t,a,b=last;assert tag=='B' and type(i)==int and type(t)==int and 0<=i<NV and l[i]<t<h[i]
            l0=l.copy();h0=h.copy();h0[i]=t;ct+=visit(l0,h0,a)
            l0=l.copy();h0=h.copy();l0[i]=t;ct+=visit(l0,h0,b)
        return ct+1
    with grid(q):return visit(*initial(w,q),tree)
