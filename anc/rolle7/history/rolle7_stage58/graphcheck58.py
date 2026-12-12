"""Reconstruct necessary transitions and exhaust the finite graph using integer sign tests."""
from base58 import *
from collections import deque
from bisect import bisect_right
from functools import lru_cache
import operator
def par(n):return 1 if n%2==0 else -1
@lru_cache(12000)
def info(w):
    at=[[i for i,v in enumerate(w) if v==str(d)] for d in range(7)]
    pre=[[sum(j<i for j in a) for a in at] for i in range(29)]
    return at,pre
def marked(w,p,g,poly,anchor,known,full,walls):
    from shapes58 import details
    fixed=poly is not None
    integ=fixed and isinstance(poly,dict)
    if integ:
        from integrated58 import table
        k,marks,isp=table(*poly['integral']);assert g==poly['integral'][-1] and marks==len(anchor)

    if fixed and not integ:
        assert len(anchor)==2 and len(poly)>1 and poly[-1]>0
        rows=details(poly);k=len(poly)-1
    elif not fixed:
        assert len(anchor)==len(p) and all(j>=1 for j in p)
        k=sum(p);assert k<=7
    assert sorted(anchor)==anchor and 0<=min(anchor)<=max(anchor)<=28 and g in (-1,1)
    m=len(anchor);start=tuple(anchor);rootcount=info(w)[1]
    bounded=True
    if not fixed:
        want=[0]*(m+1);dist=[0]*(m+1)
        for t in info(w)[0][0]:dist[bisect_right(start,t)]+=1
        far=7-k
        bounded=far>=3 or (far==2 and g>0) or max(p)>=3
        if far==2:want[0]+=1;want[-1]+=1
        if far==1:want[0 if g>0 else m]+=1
        targets=[];right=k
        for j,h in enumerate(start):
            right-=p[j]
            side=-par(7-rootcount[h][0])*g*par(right);targets.append(side)
            if p[j]==2:
                bounded|=side<0;want[j]+=1;want[j+1]+=1
            if p[j]==1:want[j+int(side>0)]+=1
        bounded|=want!=dist
    elif not integ:
        from shapes58 import exact
        assert (k==7 and g<0) or k<=4 or (k==5 and g>0) or exact(tuple(poly))
    @lru_cache(None)
    def speeds(slot,d,at):
        if d>k:return (0,)
        if integ:return isp(slot,d,at)
        if fixed:
            if at:sg=[rows[d][6+slot]]
            else:sg=rows[d][slot*2:slot*2+2]
        else:
            left=sum(p[:slot]);n=k-d
            if at:
                if d<p[slot]:return (0,)
                l=max(0,left-(d-p[slot]));h=min(n,left)
            else:
                l=max(left-d,sum(max(a-d,0) for a in p[:slot]))
                h=min(left,n-sum(max(a-d,0) for a in p[slot:]))
            sg=[par(n-l)] if l==h else [-1,1]
        return tuple(sorted({-g*v for v in sg}))
    queue=deque([(w,start)]);seen=set(queue)
    while queue:
        s,a=queue.popleft();at,pre=info(s);groups=[bisect_right(a,j) for j in range(28)]
        if k==7 and g<0:
            if (s.startswith('0123456') and a[0]>=7) or (s.endswith('6543210') and a[-1]<=21):return 0
        elif not bounded:
            prefix=''.join(str(d) for d in range(k+1))
            end=((far==0 or (far==1 and g<0)) or s.startswith(prefix)) and ((far==0 or (far==1 and g>0)) or s.endswith(prefix[::-1]))
            last=-1
            for j,h in enumerate(a):
                if p[j]==1:
                    v=h-int(targets[j]<0);end&=last<v<28 and v>=0 and s[v]=='0';last=v
                else:
                    v=h-(2 if h>=2 and s[h-1]=='1' else 1);end&=v>last and v>=0 and s[v:v+3]=='010' and h in (v+1,v+2);last=v+2
            if end:return 0
        nxt=[]
        for i in range(27):
            b=groups[i]
            if s[i:i+3]=='010' and groups[i+2]==b and (s,i,2) not in walls:
                if any(-v*par(5-pre[i][2])>0 for v in speeds(b,0,False)):return 0
            d,e=map(int,s[i:i+2])
            if abs(d-e)<2 or groups[i+1]!=b or (s,i,1) in walls:continue
            val=lambda j,t:par(6-t-pre[j][t+1]) if t<6 else 1
            left=[v*val(i,d) for v in speeds(b,d,False)];right=[v*val(i+1,e) for v in speeds(b,e,False)]
            if not any(x>y or x==y!=0 for x in left for y in right):continue
            if max(d,e)>k:
                h=i if d>k else i+1;mov=min(d,e);stat=max(d,e);r=pre[h][stat]
                src=info(w)[0][stat][r];cnt=rootcount[src][mov]
                if pre[h][mov]!=cnt or par(7-mov-cnt) not in speeds(b,mov,False):continue
            v=s[:i]+s[i+1]+s[i]+s[i+2:]
            if v in known:return 0
            if v in full:nxt.append((v,a))
        for j,h in enumerate(a):
            for shift in (-1,1):
                i=h-int(shift<0)
                if i<0 or i>=28 or (shift<0 and j and a[j-1]==h) or (shift>0 and j+1<m and a[j+1]==h):continue
                d=int(s[i]);cnt=rootcount[start[j]][d]
                if pre[h][d]!=cnt:continue
                v=par(7-d-cnt)
                if v not in speeds(j,d,True):continue
                den=par(6-d-pre[i][d+1]) if d<6 else 1
                if v*den*shift>=0:continue
                b=list(a);b[j]+=shift;nxt.append((s,tuple(b)))
        for v in nxt:
            if v not in seen:seen.add(v);queue.append(v)
    return len(seen)

def factored(w,mask,g,known,full,walls,translate=False):
    k=mask.bit_count();n=7-k
    assert 0<mask<127 and g in (-1,1) and (translate or k!=5 or g>0)
    start=(w,mask);q=deque([start]);seen={start}
    while q:
        s,m=q.popleft();at,pre=info(s);r=at[0];fixed=[i for j,i in enumerate(r) if m&(1<<j)]
        if translate: # bits mark the zeros translating to the right
            if m==((1<<k)-1)<<n:
                v=s[:n*(n+1)//2];u=s[28-k*(k+1)//2:]
                if all(v.count(str(d))==max(0,n-d) and u.count(str(d))==max(0,k-d) for d in range(7)):return 0
        elif n==1 and (r[0]==0 and 0 not in fixed if g>0 else r[-1]==27 and 27 not in fixed):return 0
        sp=[];ext=[];nxt=[]
        for i,c in enumerate(s):
            d=int(c);a=sum(j<i for j in fixed);moved=pre[i][0]-a
            v=-g*par(n-1-moved);extreme=0
            if d==0:
                if i in fixed:vs=(1 if translate else 0,)
                elif translate:vs=(0,)
                else:
                    vs=(v,)
                    if n<=2 or n==3 and moved==1:extreme=v
                if s[i:i+3]=='010' and (s,i,2) not in walls:
                    x=i in fixed;y=i+2 in fixed;rank=pre[i][0]
                    if not translate and not x and not y and v>0:return 0
                    if (x and not y if translate else (x!=y and (v<0 if x else v>0))):nxt.append((s,m^(3<<rank)))
            elif translate:vs=(0,1)
            elif d>k:vs=(0,)
            elif n==1:vs=(-g,)
            else:
                l=max(0,a-d,pre[i][d]-n+1);h=min(k-d,a,pre[i][d])
                vs=(-g*par(k-d-l+6-d-pre[i][d+1]),) if l==h else (-1,1)
            sp.append(vs);ext.append(extreme)
        for i in range(27):
            d,e=map(int,s[i:i+2])
            if abs(d-e)<2 or (s,i,1) in walls:continue
            if translate:
                if (d==0 and i not in fixed) or (e==0 and i+1 in fixed):continue
            elif ext[i]<0 or ext[i+1]>0 or not any(a>b or a==b!=0 for a in sp[i] for b in sp[i+1]):continue
            v=s[:i]+s[i+1]+s[i]+s[i+2:]
            if v in known:return 0
            if v in full:nxt.append((v,m))
        for v in nxt:
            if v not in seen:seen.add(v);q.append(v)
    return len(seen)
