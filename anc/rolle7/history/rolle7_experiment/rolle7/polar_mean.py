"""Mean-polar quintic of a septic: exact root bounds and linear certificates.

For centered P, -[7P-xP'] has degree five with positive leading term.
Its derivatives have one simple root in each parent interval wholly to one
side of the mean. Known signs tighten those disjoint intervals exactly.
"""
from functools import lru_cache
from math import gcd
from .quadratic import model as root_model,ordering
from .linear import node_forms
from .joint_factors import lin
from .certificate_lp import Solver as LinearSolver

def root_bounds(w):
    pos=[[i for i,c in enumerate(w) if c==str(j)] for j in range(7)];mean=pos[6][0];result=[]
    for j in range(5):
        r=pos[j];y=pos[j+1];bounds=[]
        for i in range(len(r)-1):
            if r[i+1]<mean:bounds.append([y[i],r[i+1]])
            elif r[i]>mean:bounds.append([r[i],y[i]])
        if len(bounds)!=5-j:raise ValueError('Invalid mean-polar interval count')
        n=5-j
        for x,c in enumerate(w):
            def sign(d):return 0 if int(c)==d else (-1)**sum(t>x for t in pos[d])
            s,t=sign(j),sign(j+1);u=t*((mean>x)-(mean<x))
            if s==0:known=-u
            elif u==0 or s*u>0:known=-s
            else:continue
            if known not in(-1,1):raise ValueError('Unexpected vanishing polar term')
            left=sum(b<=x for a,b in bounds);inside=[i for i,(a,b) in enumerate(bounds) if a<x<b]
            if len(inside)>1:raise ValueError('Overlapping mean-polar intervals')
            if inside:
                i=inside[0];bounds[i][0 if known==(-1)**(n-left) else 1]=x
            elif known!=(-1)**(n-left):raise ValueError('Mean-polar sign conflict')
        result.append(bounds)
    return result

@lru_cache(None)
def model():
    pn,PV,*_=root_model(7);qn,QV,*_=root_model(5);d=32
    P=[{i:a for i,a in enumerate(v) if a} for v in PV]
    Q=[dict([(21+i,a) for i,a in enumerate(v) if a]+[(31,1)]) for v in QV]
    rows=[];lookup={};base=set()
    def put(v,universal=True):
        if not v:raise ValueError('Zero strict polar form')
        g=gcd(*v.values());key=tuple(sorted((i,a//g) for i,a in v.items()))
        if key not in lookup:lookup[key]=len(rows);rows.append(key)
        idx=lookup[key]
        if universal:base.add(idx)
        return idx
    for n,V,nodes in ((7,P,pn),(5,Q,qn)):
        _,_,B=node_forms(n)
        for row in B:put(lin([(a,v) for a,v in zip(row,V) if a]))
        for j in range(n-1):
            for i,y in enumerate(nodes[j+1]):
                put(lin([(1,V[y]),(-1,V[nodes[j][i]])]));put(lin([(1,V[nodes[j][i+1]]),(-1,V[y])]))
    gaps={(a,b):put(lin([(1,P[b]),(-1,P[a])]),False) for a in range(28) for b in range(28) if a!=b}
    indices={}
    for j,group in enumerate(qn):
        for i,node in enumerate(group):
            for k in range(28):
                indices[j,i,k,0]=put(lin([(1,Q[node]),(-1,P[k])]),False)
                indices[j,i,k,1]=put(lin([(-1,Q[node]),(1,P[k])]),False)
    return rows,base,gaps,indices,d

def active_rows(w):
    rows,base,gaps,indices,d=model();order=ordering(w);active=set(base)
    active.update(gaps[a,b] for a,b in zip(order,order[1:]))
    for j,row in enumerate(root_bounds(w)):
        for i,(lo,hi) in enumerate(row):active.add(indices[j,i,order[lo],0]);active.add(indices[j,i,order[hi],1])
    return active

def verify(w,cert):
    if isinstance(cert,dict):
        from .words import validate_word
        validate_word(w,7)
        if cert!={'kind':'sign_conflict'}:raise ValueError('Invalid combinatorial polar certificate')
        try:root_bounds(w)
        except ValueError as error:
            if str(error)=='Mean-polar sign conflict':return
            raise
        raise ValueError('Claimed polar sign conflict did not occur')
    rows,_,_,_,d=model();active=active_rows(w);total=[0]*d;seen=set()
    if not cert:raise ValueError('Empty polar certificate')
    for i,a in cert:
        if type(i)is not int or type(a)is not int or a<=0 or i not in active or i in seen:raise ValueError('Invalid polar term')
        seen.add(i)
        for j,v in rows[i]:total[j]+=a*v
    if any(total):raise ValueError('Mean-polar identity failed')

def core(w,cert):
    verify(w,cert);order=ordering(w)
    return list(zip(order,order[1:]))

def solver(seconds=3):
    rows,base,_,_,d=model();numeric=LinearSolver(rows,base,d,active_rows,verify,seconds)
    class PolarSolver:
        def solve(self,w):
            try:root_bounds(w)
            except ValueError as error:
                if str(error)=='Mean-polar sign conflict':return {'kind':'sign_conflict'},0
                raise
            return numeric.solve(w)
    return PolarSolver()
