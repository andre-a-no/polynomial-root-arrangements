"""Exhaust all permitted decorated word transitions, using the full original wave."""
from collections import deque
from bisect import bisect_right
from functools import lru_cache
from base59 import families
from graphcheck58 import info,par
from shapes58 import details,exact
from generic59 import regular
from jetcheck59 import check_signs

@lru_cache(None)
def tails():return {r['tail'] for r in families()}

@lru_cache(4096)
def tables(kind,coeff,g):
    assert g in (-1,1)
    if kind=='jet':
        k=len(coeff);sectors,on=check_signs(coeff)
        finite=(k<=4 or k==5 and g>0 or any(
            row[d]==row[d+1]==(0,0) for row in on for d in range(1,min(k-1,6))) or
            any(row[:3]==[(0,0)]*3 for row in on))
    else:
        assert kind in ('two','mixed') and len(coeff)<=8 and coeff[-1]>0
        k=len(coeff)-1;rows=details(coeff)
        sectors=[[tuple(r[2*j:2*j+2]) for r in rows] for j in range(3)]
        on=[[(r[6+j],r[6+j]) for r in rows] for j in range(2)]
        finite=k<=4 or k==5 and g>0 or exact(coeff)
    mode='drop' if k==7 and g<0 else 'finite' if finite else 'cluster'
    return k,mode,sectors,on

def replay(word,proof,known,full):
    kind,z,g,anchors=proof
    k,mode,sectors,on=tables(kind,tuple(z),g)
    if kind=='mixed':
        assert mode=='drop'
        return replay_mixed(word,z,g,anchors,known,full)
    m=len(on);start=tuple(anchors);assert len(start)==m and tuple(sorted(start))==start and 0<=min(start)<=max(start)<=28
    source,initial_count=info(word)
    def speed(interval):return {-g*q for q in interval}
    queue=deque([(word,start)]);seen=set(queue)
    while queue:
        s,a=queue.popleft();at,ct=info(s)
        if mode=='drop':
            if ((a[0]>=7 and s.startswith('0123456') and s[7:] in tails()) or
                (a[-1]<=21 and s.endswith('6543210') and s[:21] in tails())):return 0
        elif mode=='cluster':
            def consistent(j):
                def near(pos):
                    d=int(s[pos])
                    return d<=k and on[j][d][0]<=0<=on[j][d][1]
                l=r=a[j]
                while l and near(l-1):l-=1
                while r<28 and near(r):r+=1
                for d in range(min(k,6)+1):
                    h=d
                    while h<=min(k,6) and on[j][h]==(0,0):h+=1
                    if ct[r][d]-ct[l][d]<h-d:return False
                return True
            if all(consistent(j) for j in range(m)):return 0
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

def replay_mixed(w,z,g,anchors,known,full):
    root,pre=info(w);k=len(z)-1;rows=details(z);a0,b0=anchors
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
