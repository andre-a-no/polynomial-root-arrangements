"""Directed graph for a polynomial deformation with up to two pinned derivative roots."""
from base64_stage import *
from check59 import info,par,tails
from generic59 import regular
from jetcheck59 import check_signs
from collections import deque
from bisect import bisect_left
def replay(w,p,known,full):
    typ,program,g,a0=p;degree=7;drop=True
    if typ=='finite2':
        from finite64 import signs,mask
        degree=len(program)-1;drop=False
        inside,at=signs(tuple(program))
        def speed(t):return tuple(sorted(-g*x for x in t))
        sectors=[[speed(t) for t in z] for z in inside];on=[[speed(t) for t in z] for z in at]
    elif typ=='finitejets':
        assert g==1 and len(program)==7;drop=False
        inside,at=check_signs(tuple(program))
        sectors=[[(-t[1],-t[0]) for t in z] for z in inside];on=[[(-t[1],-t[0]) for t in z] for z in at]
    elif typ=='turn2':
        assert g==-1
        from direction63 import shape
        k,mode,sectors,on=shape(tuple(program),g);assert k==7 and mode=='drop'
    else:
        assert typ=='anchors' and g==-1 and len(program)==7
        sectors,on=check_signs(tuple(program))
    m=len(on);assert 2<=m<=4
    a0=tuple(a0);assert len(a0)==m and tuple(sorted(a0))==a0 and 0<=a0[0]<=a0[-1]<=56
    fixed=[j for j,h in enumerate(a0) if h%2]
    assert 1<=len(fixed)<=2 and len({a0[j] for j in fixed})==len(fixed)
    kinds=tuple(int(w[a0[j]//2]) for j in fixed)
    if drop:assert regular(kinds+(-1,)*(2-len(kinds)))
    else:
        bits=sum(1<<j for j,v in zip(fixed,kinds) if v==0)
        if typ=='finitejets':
            from jetfinite64 import uniform
            assert uniform(at,bits)
        else:assert mask(tuple(program),g)&(1<<bits)
    assert all(on[j][v]==(0,0) for j,v in zip(fixed,kinds))
    _,initial=info(w);queue=deque([(w,a0)]);seen=set(queue)
    while queue:
        s,a=queue.popleft();_,ct=info(s)
        if drop and ((a[0]>=14 and s.startswith('0123456') and s[7:] in tails()) or
            (a[-1]<=42 and s.endswith('6543210') and s[:21] in tails())):return 0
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
