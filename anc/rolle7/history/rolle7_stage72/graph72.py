"""Graph transitions with a joint, quarter-by-quarter two-anchor sign test."""
from collections import deque
from bisect import bisect_left,bisect_right
from mixed64 import details
from check59 import info,par,tails,regular
from direction63 import shape
from finite64 import signs,mask
from bern72 import barrier_pair,incompatible

def individual_barrier(w,i,slots,sector,poly,g):
    return any(incompatible(w,i,h,j,sector,poly,g) for j,h in enumerate(slots))

def replay(word,p,known,full):
    typ,z,g,a=p
    assert word in full and 2<=len(z)<=8 and z[-1]>0 and g in (-1,1)
    variant,mode=typ.split("_",1)
    assert variant in ("bern","arc","exact")
    barrier=barrier_pair if variant=="arc" else individual_barrier
    if variant=="exact":
        from exact72 import exact_barrier as barrier
    if mode=="drop72":
        assert g==-1 and len(z)==8
        return drop(word,z,g,a,known,full,barrier)
    if mode=="pin72":return finite(word,["finite2",z,g,a],known,full,barrier)
    assert mode in ("freedrop72","freefinite72")
    return opened(word,[mode,z,g,a],known,full,barrier)

def drop(w,z,g,anchors,known,full,barrier):
    root,pre=info(w);k=len(z)-1;rows=details(tuple(z));a0,b0=anchors
    assert 0<=a0<b0<=56 and (a0%2 or b0%2)
    kinds=[int(w[x//2]) if x%2 else -1 for x in anchors]
    mask=0
    for j,d in enumerate(kinds):
        if d>=0:
            assert d<=k and rows[d][6+j]==0
            if d==0:mask|=1<<j
    assert k==7 and g==-1 and regular(tuple(kinds))
    def speeds(j,d,on=False):
        if on:return (-g*rows[d][6+j],)
        return tuple(sorted({-g*v for v in rows[d][2*j:2*j+2]}))
    start=(w,tuple(anchors));queue=deque([start]);seen={start}
    while queue:
        s,a=queue.popleft();at,ct=info(s)
        if (a[0]>=14 and s.startswith("0123456") and s[7:] in tails()) or (a[-1]<=42 and s.endswith("6543210") and s[:21] in tails()):return 0
        def own(i):return a.index(2*i+1) if 2*i+1 in a else -1
        def slot(i):return sum(u<2*i+1 for u in a)
        def den(i,d):return par(6-d-ct[i][d+1]) if d<6 else 1
        nxt=[]
        for i in range(27):
            if s[i:i+3]=='010' and not any(kinds[j]<0 and 2*i+1<v<2*i+5 for j,v in enumerate(a)):
                l,r,c=own(i),own(i+2),own(i+1)
                if l>=0 or r>=0:
                    if min(l,r)<0 and rows[1][6+max(l,r)]!=0:return 0
                else:
                    v=speeds(c,0,True) if c>=0 else speeds(slot(i),0)
                    if any(-t*par(5-ct[i][2])>0 for t in v):return 0
            d,e=map(int,s[i:i+2]);l,r=own(i),own(i+1)
            if abs(d-e)<2 or 2*i+2 in a or min(l,r)>=0:continue
            b=list(a)
            if max(l,r)>=0:
                j,n,p,dig=(l,i,i+1,e) if l>=0 else (r,i+1,i,d)
                c=pre[anchors[j]//2][dig];v=par(7-dig-c)
                if ct[n][dig]!=c or v not in speeds(j,dig,True):continue
                if (1 if l<0 else -1)*v*den(p,dig)<=0:continue
                b[j]=2*p+1
            else:
                j=slot(i);left=[x*den(i,d) for x in speeds(j,d)];right=[x*den(i+1,e) for x in speeds(j,e)]
                if not any(x>y or x==y!=0 for x in left for y in right):continue
                if max(d,e)>k:
                    n=i if d>k else i+1;mov=min(d,e);stat=max(d,e);t=root[stat][ct[n][stat]];c=pre[t][mov]
                    if ct[n][mov]!=c or par(7-mov-c) not in speeds(j,mov):continue
            if l<0 and r<0 and barrier(s,i,a,slot(i),tuple(z),g):
                continue
            v=s[:i]+s[i+1]+s[i]+s[i+2:]
            if v in known:return 0
            if v in full:nxt.append((v,tuple(b)))
        for j,h in enumerate(a):
            if kinds[j]>=0:continue
            for shift in (-1,1):
                i=h//2-(shift<0)
                if not 0<=i<28 or own(i)>=0:continue
                b=list(a);b[j]+=2*shift
                if b[0]>b[1]:continue
                d=int(s[i]);c=pre[anchors[j]//2][d];v=par(7-d-c)
                if ct[h//2][d]!=c or v not in speeds(j,d,True) or v*den(i,d)*shift>=0:continue
                nxt.append((s,tuple(b)))
        for v in nxt:
            if v not in seen:seen.add(v);queue.append(v)
    return len(seen)

def finite(w,p,known,full,barrier):
    typ,program,g,a0=p
    assert typ=='finite2' and g in (-1,1)
    from finite64 import signs,mask
    degree=len(program)-1
    program=tuple(program)
    inside,at=signs(program)
    def speed(t):return tuple(sorted(-g*x for x in t))
    sectors=[[speed(t) for t in z] for z in inside];on=[[speed(t) for t in z] for z in at]
    m=len(on);assert m==2
    a0=tuple(a0);assert len(a0)==m and tuple(sorted(a0))==a0 and 0<=a0[0]<=a0[-1]<=56
    fixed=[j for j,h in enumerate(a0) if h%2]
    assert 1<=len(fixed)<=2 and len({a0[j] for j in fixed})==len(fixed)
    kinds=tuple(int(w[a0[j]//2]) for j in fixed)
    bits=sum(1<<j for j,v in zip(fixed,kinds) if v==0)
    assert mask(program,g)&(1<<bits)
    assert all(on[j][v]==(0,0) for j,v in zip(fixed,kinds))
    _,initial=info(w);queue=deque([(w,a0)]);seen=set(queue)
    while queue:
        s,a=queue.popleft();_,ct=info(s)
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
            if i not in owner and i+1 not in owner:
                if barrier(s,i,a,b,program,g):continue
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

def opened(word,p,known,full,barrier):
    typ,z,g,anchors=p
    z=tuple(z)
    assert len(z)>=2 and len(z)<=8 and z[-1]>0 and g in (-1,1)
    if typ=="freedrop72":
        k,mode,sectors,on=shape(z,g)
        assert k==7 and mode=="drop"
    elif typ=="freefinite72":
        k=len(z)-1
        assert mask(z,g)&1
        mode="finite"
        sectors,on=signs(z)
    else:raise ValueError(typ)
    m=len(on);start=tuple(anchors);assert len(start)==m and tuple(sorted(start))==start and 0<=min(start)<=max(start)<=28
    assert len(start)==2 and start[0]<start[1] and word in full
    source,initial_count=info(word)
    def speed(interval):return {-g*q for q in interval}
    queue=deque([(word,start)]);seen=set(queue)
    while queue:
        s,a=queue.popleft();at,ct=info(s)
        if mode=='drop':
            if ((a[0]>=7 and s.startswith('0123456') and s[7:] in tails()) or
                (a[-1]<=21 and s.endswith('6543210') and s[:21] in tails())):return 0
        slots=[bisect_right(a,i) for i in range(28)]
        def den(i,d):return par(6-d-ct[i][d+1]) if d<6 else 1
        moves=[]
        for i in range(27):
            b=slots[i]
            if s[i:i+3]=='010' and slots[i+2]==b:
                if any(g*q*par(5-ct[i][2])>0 for q in sectors[b][0]):return 0
            d,e=map(int,s[i:i+2])
            if abs(d-e)<2 or slots[i+1]!=b:continue
            u=[q*den(i,d) for q in speed(sectors[b][d])]
            v=[q*den(i+1,e) for q in speed(sectors[b][e])]
            if not any(x>y or x==y!=0 for x in u for y in v):continue
            if max(d,e)>k:
                j=i if d>k else i+1;mov=min(d,e);stat=max(d,e)
                initial=source[stat][ct[j][stat]];n=initial_count[initial][mov]
                if n!=ct[j][mov] or par(7-mov-n) not in speed(sectors[b][mov]):continue
            if barrier(s,i,tuple(2*h for h in a),b,tuple(z),g):continue
            other=s[:i]+s[i+1]+s[i]+s[i+2:]
            if other in known:return 0
            if other in full:moves.append((other,a))
        for j,h in enumerate(a):
            for delta in (-1,1):
                i=h-(delta<0)
                if not 0<=i<28 or (delta<0 and j and a[j-1]==h) or (delta>0 and j+1<m and a[j+1]==h):continue
                d=int(s[i]);n=initial_count[start[j]][d];v=par(7-d-n)
                if ct[h][d]!=n or v not in speed(on[j][d]) or v*den(i,d)*delta>=0:continue
                updated=list(a);updated[j]+=delta;moves.append((s,tuple(updated)))
        for state in moves:
            if state not in seen:seen.add(state);queue.append(state)
    return len(seen)

