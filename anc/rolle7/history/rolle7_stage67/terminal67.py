"""Certify a finite pencil using the ordered arrangement of the limiting polynomial."""
from collections import deque
from bisect import bisect_left
from functools import lru_cache
import sympy as sp
from check59 import info,par
from finite64 import signs
@lru_cache(maxsize=2048)
def endpoint(coeff):
    assert len(coeff)==8 and coeff[-1]>0 and all(type(c)==int for c in coeff)
    x=sp.symbols('x');p=sp.Poly.from_list(list(reversed(coeff)),x,domain=sp.QQ)
    fs=[p]
    for _ in range(6):fs.append(fs[-1].diff())
    # One square-free polynomial isolates distinct real coordinates in all layers.
    joint=sp.Poly(1,x,domain=sp.QQ)
    for f in fs:joint=joint.lcm(f.sqf_part())
    intervals=[q for q,m in joint.intervals(eps=sp.Rational(1,10**18))]
    # A rational isolated root must not occur at an endpoint of another interval.
    if any(b>=c for (a,b),(c,d) in zip(intervals,intervals[1:])):
        bounds=joint.intervals(eps=sp.Rational(1,10**40))
        intervals=[q for q,m in bounds]
    assert all(b<c for (a,b),(c,d) in zip(intervals,intervals[1:]))
    result=[]
    for f in fs:
        indices=[]
        for factor,m in f.sqf_list()[1]:
            for i,(l,h) in enumerate(intervals):
                if (factor.eval(l)==0 if l==h else factor.eval(l)*factor.eval(h)<0):indices.extend([i]*m)
        if len(indices)<f.degree():return None
        assert len(indices)==f.degree()
        result.append(tuple(sorted(indices)))
    return tuple(result)
def compatible(w,tr):
    if tr is None:return False
    ct=[0]*7;prior=-1
    for d in map(int,w):
        k=tr[d][ct[d]];ct[d]+=1
        if k<prior:return False
        prior=k
    return True
def replay(w,p,known,full):
    typ,program,g,a0=p;degree=7
    assert typ=='terminal67' and g==1 and len(program)==8
    terminal=endpoint(tuple(program))
    inside,at=signs(tuple(program))
    sectors=[[tuple(sorted(-v for v in x)) for x in z] for z in inside]
    on=[[tuple(sorted(-v for v in x)) for x in z] for z in at]
    m=len(on);assert 2<=m<=4
    a0=tuple(a0);assert len(a0)==m and tuple(sorted(a0))==a0 and 0<=a0[0]<=a0[-1]<=56
    fixed=[j for j,h in enumerate(a0) if h%2]
    assert 1<=len(fixed)<=2 and len({a0[j] for j in fixed})==len(fixed)
    kinds=tuple(int(w[a0[j]//2]) for j in fixed)
    assert all(on[j][v]==(0,0) for j,v in zip(fixed,kinds))
    _,initial=info(w);queue=deque([(w,a0)]);seen=set(queue)
    while queue:
        s,a=queue.popleft();_,ct=info(s)
        if compatible(s,terminal):return 0
        owner={h//2:j for j,h in enumerate(a) if h%2}
        def den(i,d):return par(6-d-ct[i][d+1]) if d<6 else 1
        def add(v,b):
            t=(v,tuple(b))
            if t not in seen:seen.add(t);queue.append(t)
        for i in range(27):
            b=bisect_left(a,2*i+1)
            if s[i:i+3]=='010' and not any(2*i+1<h<2*i+5 and h%2==0 for h in a):
                pins=[owner[j] for j in (i,i+2) if j in owner]
                if pins:
                    if len(pins)==1 and i+1 not in owner:
                        j=pins[0];pos=a[j]//2
                        original=par(6-initial[a0[j]//2][1])
                        now=par(6-ct[pos][1])
                        if now==original and on[j][1][0]<=original<=on[j][1][1]:
                            updated=list(a);updated[j]=2*(2*i+2-pos)+1
                            add(s,updated)
                else:
                    v=on[owner[i+1]][0] if i+1 in owner else sectors[b][0]
                    if any(-t*par(5-ct[i][2])>0 for t in v):return 0
            d,e=map(int,s[i:i+2])
            if abs(d-e)<2 or 2*i+2 in a or i in owner and i+1 in owner:continue
            updated=list(a)
            if i in owner or i+1 in owner:
                n=i if i in owner else i+1;mov=2*i+1-n;dig=int(s[mov]);j=owner[n]
                c=initial[a0[j]//2][dig];v=par(7-dig-c)
                if ct[n][dig]!=c or not (on[j][dig][0]<=v<=on[j][dig][1]):continue
                if (1 if n>i else -1)*v*den(mov,dig)<=0:continue
                updated[j]=2*mov+1
            else:
                left=[x*den(i,d) for x in sectors[b][d]];right=[x*den(i+1,e) for x in sectors[b][e]]
                if not any(x>y or x==y!=0 for x in left for y in right):continue
                if max(d,e)>degree:
                    pos=i if d>degree else i+1;mov=min(d,e);stat=max(d,e)
                    initial_pos=info(w)[0][stat][ct[pos][stat]]
                    count=initial[initial_pos][mov]
                    if ct[pos][mov]!=count or not (sectors[b][mov][0]<=par(7-mov-count)<=sectors[b][mov][1]):continue
            other=s[:i]+s[i+1]+s[i]+s[i+2:]
            if other in known:return 0
            if other in full:add(other,updated)
        for j,h in enumerate(a):
            if h%2:continue
            for shift in (-1,1):
                i=h//2-int(shift<0)
                if not 0<=i<28 or i in owner:continue
                updated=list(a);updated[j]+=2*shift
                if (j and updated[j-1]>updated[j]) or (j+1<m and updated[j+1]<updated[j]):continue
                d=int(s[i]);c=initial[a0[j]//2][d];v=par(7-d-c)
                if ct[h//2][d]!=c or not (on[j][d][0]<=v<=on[j][d][1]) or v*den(i,d)*shift>=0:continue
                add(s,updated)
    return len(seen)
