"""Reconstruct necessary conditions from the word, then check integer certificates."""
from base52 import *
import numpy as np,math
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from scipy.sparse import csr_matrix
from support50 import full_rows,chart_directions
from verify49 import parent_data
from dynamic import rules
from cover49 import allowed
from verify_lp49 import D as PROJD
H=2**26
U=4096
@lru_cache(maxsize=1)
def inherit():return parent_data(S49/'stage48.zip')[-1]
def normal(arr):
    return [r//math.gcd(*map(int,r)) for r in arr if np.min(r)<0]
def span(i,j):
    return np.array([int(min(i,j)<=k<max(i,j)) for k in range(27)],dtype=np.int64)
def initial(w):
    A,E=full_rows(w);reg,old,db=inherit();q=[j for j,c in enumerate(w) if c=='1']
    direct=rules(w,reg,True);extra=[];norm=span(q[0],q[-1]);at=0
    for length in (3,4,5):
        for first in range(7-length):
            last=first+length-1;k=direct[at];at+=1
            if k and (first==0 or last==5):
                outer=(q[last],q[last+1]) if first==0 else (q[first-1],q[first])
                extra.append((k-1)*span(q[first],q[last])-span(*outer))
    for oriented,k,idx in [(w,direct[-2],(0,4)),(w[::-1],direct[-1],(1,5))]:
        parts=allowed(oriented,k,db,old,True);a=min(lo for lo,hi in parts);b=max(hi for lo,hi in parts)
        v=span(q[idx[0]],q[idx[1]])
        extra.extend((65536*v-a*norm,b*norm-65536*v))
    return np.unique(np.vstack([A,*normal(extra)]),axis=0),E
def dual_rows(A,E,records,objectives,scale,projection=False):
    M=np.vstack((A,E));mr=int(abs(M).max());rr=[];cc=[];vv=[];seen=set();targets=[];tol=[]
    for z,item in enumerate(records):
        if projection:
            k,value,b,weights=item;s,u,v=objectives[k];targets.append(scale*s*u-b*v);tol.append((value,b))
        else:
            k,b,e,weights=item;s,u,v=objectives[k];targets.append(scale*s*u-b*v);tol.append(e);assert e>=0
            assert (0<b<=scale) if s==1 else (-scale<b<=0)
        assert 0<=k<len(objectives) and k not in seen;seen.add(k)
        assert len({j for j,n in weights})==len(weights) and mr*sum(abs(n) for j,n in weights)+abs(b)+8*scale<2**62
        for j,n in weights:
            assert 0<=j<len(M) and (j>=len(A) or n>=0);rr.append(z);cc.append(j);vv.append(n)
    if not records:return
    matrix=csr_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(len(records),len(M)))
    residual=np.asarray(targets)-matrix@M
    for lower,t in zip(residual.min(axis=1),tol):
        if projection:
            v,b=t;assert v<=65536*(b+2*min(0,int(lower)))//scale
        else:assert int(lower)>=-t
def verify_shape(w,A,E,proof):
    I=[i for i,c in enumerate(w) if c=='2'];basis=[span(x,y) for x,y in zip(I,I[1:])];norm=span(I[0],I[-1]);directions=chart_directions()
    objectives=[(1,np.asarray(d)@np.array(basis),norm) for d in directions]
    dual_rows(A,E,proof,objectives,PROJD,True)
    result=[min(d)*65536 for d in directions]
    for k,value,b,p in proof:result[k]=value
    return result
def check_farkas(A,E,proof):
    M=np.vstack((A,E));assert proof and len({j for j,n in proof})==len(proof)
    assert all(0<=j<len(M) and (j>=len(A) or n>=0) for j,n in proof)
    v=[sum(int(M[j,k])*n for j,n in proof) for k in range(27)]
    assert max(v)<=0 and min(v)<0
def harmonic(w,A,E,proof):
    constraints=[];objectives=[]
    for layer in range(5):
        x=[i for i,c in enumerate(w) if c==str(layer)];z=[i for i,c in enumerate(w) if c==str(layer+1)]
        for y in z:
            sides=[sorted((i for i in x if i<y),reverse=True),[i for i in x if i>y]]
            blocks=[]
            for side in sides:
                block=[]
                for root in side[1:]:
                    block.append(len(objectives))
                    for s in (1,-1):objectives.append((s,span(y,side[0]),span(y,root)))
                blocks.append(block)
            constraints.append((span(y,sides[0][0]),span(y,sides[1][0]),blocks))
    dual_rows(A,E,proof,objectives,H);cert={k:(b,e) for k,b,e,p in proof};added=[]
    ceil=lambda a,b:-((-a)//b)
    for left,right,(ls,rs) in constraints:
        for i,j,nearest,other in [(ls,rs,left,right),(rs,ls,right,left)]:
            lower=H+sum(cert.get(k,(0,0))[0] for k in i);upper=H-sum(cert.get(k+1,(-H,0))[0] for k in j)
            error=(len(j)+1)*sum(cert.get(k,(0,0))[1] for k in i)+(len(i)+1)*sum(cert.get(k+1,(0,0))[1] for k in j)
            added.append(ceil(U*upper,H)*nearest-(U*lower//H)*other+ceil(U*error,H))
    return np.unique(np.vstack([A,*normal(added)]),axis=0)
@lru_cache(maxsize=40000)
def moment(left,right,upper):
    # Direct power-basis integral, independent of discovery's Bernstein weights.
    poly=[1]
    for l,r in [*((x,64) for x in left),*((64,x) for x in right)]:
        new=[0]*(len(poly)+1)
        for k,c in enumerate(poly):new[k]+=l*c;new[k+1]+=(r-l)*c
        poly=new
    mass=sum(Fraction(c,k+1) for k,c in enumerate(poly));weighted=sum(Fraction(c,k+2) for k,c in enumerate(poly))
    assert mass>0;v=U*weighted/mass;return math.ceil(v) if upper else math.floor(v)
def moment_matrix(w,A,E,proof):
    wins=[];keys=set();ceil=lambda a,b:-((-a)//b)
    for d in range(5):
        roots=[i for i,c in enumerate(w) if c==str(d)];crit=[i for i,c in enumerate(w) if c==str(d+1)]
        def sign(i):return 0 if i in roots else (-1)**sum(j>i for j in roots)
        for a,b in combinations(range(28),2):
            if a not in roots and b not in roots:continue
            mid=[j for j in crit if a<j<b]
            if len(mid)!=1:continue
            L=[None if j==a else (j,a,j,b) for j in crit if j<=a];R=[None if j==b else (b,j,a,j) for j in crit if j>=b]
            keys.update(z for z in L+R if z is not None)
            sign_needed=(sign(b)-sign(a))*(-1)**len(R);wins.append((a,b,mid[0],L,R,sign_needed))
    order=sorted(keys,key=lambda k:(k[2:],k[:2]));objectives=[(s,span(a,b),span(c,d)) for a,b,c,d in order for s in (1,-1)]
    dual_rows(A,E,proof,objectives,H);cert={(order[k//2],k%2):(b,e) for k,b,e,p in proof};added=[]
    for a,b,y,L,R,sg in wins:
        for upper in (False,True):
            if sg>0 and not upper or sg<0 and upper:continue
            err=0;vals=[]
            for group,use_upper in [(L,not upper),(R,upper)]:
                nums=[]
                for z in group:
                    if z is None:nums.append(0);continue
                    v,e=cert.get((z,int(use_upper)),(-H if use_upper else 0,0));err+=e
                    nums.append(ceil(-64*v,H) if use_upper else (64*v)//H)
                vals.append(tuple(sorted(nums)))
            mult=(len(L)+len(R)+1)*math.comb(len(L)+len(R),len(L))
            v=moment(*vals,upper);delta=ceil(U*err*mult,H)
            added.append(delta+(1 if upper else -1)*(v*span(a,b)-U*span(a,y)))
    return np.unique(np.vstack([A,*normal(added)]),axis=0)
if __name__=='__main__':
    num=0
    for f in (P/'farkas_regional').glob('*.gz'):
        for w,proof in map(json.loads,lines(f)):check_farkas(*initial(w),proof);num+=1
    print('independently verified',num,'regional linear exclusions')
def verify_brackets(w,A,E,proof,flip):
    fixed=[i for i in range(28) if w[i] not in '01'];anchors=[i for i in fixed if w[i]=='2']
    end0,end1=anchors[0],anchors[-1]
    def coord(i):
        if i==-1:return 2*span(0,end0)-span(end0,end1)
        if i==28:return 2*span(0,end1)+span(end0,end1)
        return 2*span(0,i)
    specs=[]
    for i,c in enumerate(w):
        if c not in '01':continue
        pairs=set()
        for sequence in [fixed,anchors]:
            L=[-1]+[j for j in sequence if j<i];R=[j for j in sequence if j>i]+[28]
            pairs.add((L[-1],R[0]))
            if len(L)>1:pairs.add((L[-2],R[0]))
            if len(R)>1:pairs.add((L[-1],R[1]))
        specs.extend((i,a,b) for a,b in sorted(pairs))
    objs=[(s,coord(i)-coord(a),coord(b)-coord(a)) for i,a,b in specs for s in (1,-1)]
    dual_rows(A,E,proof,objs,H)
    ds={k:(v,e) for k,v,e,p in proof};out=[]
    for j,(i,a,b) in enumerate(specs):
        v,e=ds.get(2*j,(0,0));u,h=ds.get(2*j+1,(-H,0))
        left=(65536*v)//H;right=-((65536*u)//H);el=-( -65536*e//H);er=-( -65536*h//H)
        if flip:i,a,b,left,right,el,er=27-i,27-b,27-a,65536-right,65536-left,er,el
        if left>0 or right<65536 or a==-1 or b==28:out.append((i,a,b,left,right,el,er))
    return sorted(out)
