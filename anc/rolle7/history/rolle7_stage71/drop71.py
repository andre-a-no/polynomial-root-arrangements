"""Pinned degree-drop graph with exact relative-velocity tests at free crossings."""
from collections import deque
from mixed64 import details
from check59 import info,par,tails,regular
from velocity68 import incompatible
def replay(w,p,known,full):
    kind,z,g,anchors=p
    assert kind=="drop71" and len(z)==8 and z[-1]>0 and g==-1 and w in full
    return replay_mixed(w,z,g,anchors,known,full)

def replay_mixed(w,z,g,anchors,known,full):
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
            if l<0 and r<0 and any(incompatible(s,i,h,j,slot(i),tuple(z),g) for j,h in enumerate(a)):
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
