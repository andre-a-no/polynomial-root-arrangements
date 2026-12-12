"""Metric and coupled-moment extensions of the shared 119-factor geometry."""
from functools import lru_cache
from itertools import combinations
from math import gcd,isqrt
from . import joint_factors as old
from .quadratic import model as parent_model,ordering
from .deletion_trace import traced_bounds
from .certificate_lp import Solver as LinearSolver

lin=old.lin

def compositions(total,parts):
    if parts==1:yield (total,);return
    for i in range(total+1):
        for rest in compositions(total-i,parts-1):yield (i,)+rest

@lru_cache(None)
def geometry():
    full=tuple(range(7));pn,V,*_=parent_model();d=21
    parent=[{i:420*a for i,a in enumerate(v) if a} for v in V]
    Q={full:[[parent[i] for i in group] for group in pn]}
    for k in range(6,1,-1):
        for S in combinations(full,k):
            sm=lin([(1,parent[i]) for i in S]);assert all(a%k==0 for a in sm.values());mean={i:a//k for i,a in sm.items()}
            q=[[parent[i] for i in S]]
            for j in range(1,k):
                group=[];last=dict(mean)
                for _ in range(k-j-1):group.append(lin([(1,mean),(1,{d:420})]));last[d]=-420;d+=1
                group.append(last);q.append(group)
            Q[S]=q
    assert d==357
    return parent,Q,d

@lru_cache(None)
def model():
    previous,oldbase,gaps,bounds,d=old.model();rows=list(previous);base=set(oldbase);lookup={row:i for i,row in enumerate(rows)}
    parent,Q,dim=geometry();assert dim==d;counts={}
    def put(v,family):
        g=gcd(*v.values());key=tuple(sorted((i,a//g) for i,a in v.items() if a))
        if not key:raise ValueError('Zero metric strict form')
        if key not in lookup:lookup[key]=len(rows);rows.append(key);counts[family]=counts.get(family,0)+1
        base.add(lookup[key])
    for S,q in Q.items():
        k=len(S)
        for j in range(k-2):
            r=q[j];m=len(r);gap=lin([(1,q[-2][1]),(-1,q[-2][0])])
            span=lin([(1,r[-1]),(-1,r[0])]);ds=lin([(1,q[j+1][-1]),(-1,q[j+1][0])])
            denominator=4096;numerator=isqrt(denominator*denominator*(m-2)//m)
            if numerator*numerator*m>=denominator*denominator*(m-2):numerator-=1
            assert numerator*numerator*m<denominator*denominator*(m-2)
            put(lin([(denominator,ds),(-numerator,span)]),'span')
            if m==3:
                A=lin([(1,r[1]),(-1,r[0])]);B=lin([(1,r[2]),(-1,r[1])])
                directions=[(1,1)]+[(1,t) for t in (2,4,8,16)]+[(t,1) for t in (2,4,8,16)]+[(3,5),(5,3)]
                for t,s in directions:
                    N=t*t+t*s+s*s;n=isqrt(64*64*N)+1;assert n*n>64*64*N
                    put(lin([(3*n,gap),(-64*(2*t+s),A),(-64*(t+2*s),B)]),'cubic')
            vectors=set()
            for g in compositions(4,m-1):
                x=[0]
                for z in g:x.append(x[-1]+z)
                a=[m*z-sum(x) for z in x];gg=gcd(*a);vectors.add(tuple(z//gg for z in a))
            for a in sorted(vectors):
                N=64*64*m*(m-1)*sum(z*z for z in a);n=isqrt(N)+1;assert n*n>N
                put(lin([(n,gap)]+[(-128*z,v) for z,v in zip(a,r)]),'moment_lower')
            terms=[(-1024,gap)]
            for h in range(1,m):
                den=m*m*(m-1);num=4*h*(m-h);up=isqrt(1024*1024*num//den)+1
                assert up*up*den>1024*1024*num
                terms.extend(((up,r[h]),(-up,r[h-1])))
            put(lin(terms),'moment_upper')
        if k<3:continue
        D=lin([(1,q[-2][1]),(-1,q[-2][0])]);mean=q[-1][0]
        for index in S:
            T=tuple(i for i in S if i!=index);qt=Q[T];e=lin([(1,qt[-2][1]),(-1,qt[-2][0])]);R=lin([(1,parent[index]),(-1,mean)])
            M=k*(k-1)**2;alpha=(k-2)*(k-1)**2;beta=4*k
            for t,s in [(1,0)]+[(1,s) for s in (-8,-4,-2,-1,1,2,4,8)]+[(2,-1),(2,1)]:
                N=64*64*M*(alpha*t*t+beta*s*s);up=isqrt(N)+1;assert up*up>N
                put(lin([(up,D),(-64*alpha*t,e),(-64*beta*s,R)]),'coupled_lower')
            if index in (S[0],S[-1]):
                sign=-1 if index==S[0] else 1;up=isqrt(1024*1024*(k-2)//k)+1
                assert up*up*k>1024*1024*(k-2)
                put(lin([(up*(k-1),e),(2048*sign,R),(-1024*(k-1),D)]),'coupled_upper')
    return rows,base,gaps,bounds,d,counts

def active_rows(word):return old.active_rows(word)|model()[1]

def verify(word,cert):
    rows,_,_,_,d,_=model();active=active_rows(word);total=[0]*d;seen=set()
    if not cert:raise ValueError('Empty metric certificate')
    for i,a in cert:
        if type(i)is not int or type(a)is not int or a<=0 or i not in active or i in seen:raise ValueError('Bad metric term')
        seen.add(i)
        for j,v in rows[i]:total[j]+=a*v
    if any(total):raise ValueError('Metric identity failed')

def core(word,cert):
    verify(word,cert);rows,base,gaps,indices,d,_=model();order=ordering(word);proofs={i:set() for i in base}
    def add(i,proof):
        if i not in proofs or len(proof)<len(proofs[i]):proofs[i]=proof
    for a,b in zip(order,order[1:]):add(gaps[a,b],{(a,b)})
    for k in range(7):
        bounds,trace=traced_bounds(word,k)
        for j in range(1,6):
            for i,(lo,hi) in enumerate(bounds[j]):
                add(indices[k,j,i,order[lo],0],trace[j][i][0]);add(indices[k,j,i,order[hi],1],trace[j][i][1])
    result=set()
    for i,a in cert:result|=proofs[i]
    return sorted(result)

def solver(seconds=3):
    rows,base,_,_,d,_=model();return LinearSolver(rows,base,d,active_rows,verify,seconds)
