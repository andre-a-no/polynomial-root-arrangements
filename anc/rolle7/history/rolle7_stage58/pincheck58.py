"""Several tracked points are distinct roots of specified derivatives of the initial polynomial."""
from graphcheck58 import info,par
from bisect import bisect_left,bisect_right
from collections import deque
def check(w,p,known,full):
    _,g,pins=p;anchors=tuple(i for i,b in pins);powers=[b for i,b in pins];layers=[int(w[i]) for i in anchors];k=sum(powers)
    assert 0<k<=7 and all(0<=i<28 and h>int(w[i]) for i,h in pins) and tuple(sorted(set(anchors)))==anchors
    assert g in (-1,1) and (k<7 or g==1)
    red=[a for a,d in zip(anchors,layers) if d==0];n=7-len(red);assert n>=2
    ex=[b-(d==0) for b,d in zip(powers,layers)]
    expected=[0]*(len(pins)+1);actual=[0]*(len(pins)+1);far=7-k
    if far==2:expected[0]+=1;expected[-1]+=1
    if far==1:expected[0 if g>0 else -1]+=1
    for i in info(w)[0][0]:
        if i not in red:actual[bisect_right(anchors,i)]+=1
    bounded=far>=3 or (far==2 and g>0);locked=True
    for j,(i,d,h) in enumerate(zip(anchors,layers,ex)):
        if not h:locked=False;continue
        side=-g*par(sum(v>i for v in info(w)[0][0] if v not in red)+sum(ex[j+1:]))
        bounded|=h>=3 or (h==2 and side<0)
        if h==2:expected[j]+=1;expected[j+1]+=1
        if h==1:expected[j+int(side>0)]+=1
    assert bounded or locked and actual!=expected
    def signs(j,d,on=False):
        if d>k:return (0,)
        left=sum(powers[:j]);deg=k-d
        if on:
            if d<powers[j]:return (0,)
            lo=max(0,left-(d-powers[j]));hi=min(deg,left)
        else:
            lo=max(left-d,sum(max(x-d,0) for x in powers[:j]));hi=min(left,deg-sum(max(x-d,0) for x in powers[j:]))
        return (-g*par(deg-lo),) if lo==hi else (-1,1)
    start=(w,anchors);q=deque([start]);seen={start};src=info(w)[1]
    while q:
        s,a=q.popleft();at,ct=info(s);nxt=[];idx={i:j for j,i in enumerate(a)}
        def den(i,d):return par(6-d-ct[i][d+1]) if d<6 else 1
        for i in range(27):
            j=bisect_left(a,i);l=idx.get(i);r=idx.get(i+2)
            if s[i:i+3]=='010' and i+1 not in idx:
                if l is None and r is None:
                    if -signs(j,0)[0]*par(5-ct[i][2])>0:return 0
                elif (l is None)!=(r is None):
                    h=r if l is None else l
                    if ex[h]==0:
                        move=i if l is None else i+2;fixed=[u for u,b in zip(a,layers) if b==0]
                        v=-g*par(sum(ex[h+1:])+sum(b>move for b in at[0] if b not in fixed))
                        if (v>0 if l is None else v<0):
                            a1=list(a);a1[h]=move;nxt.append((s,tuple(a1)))
            d,e=map(int,s[i:i+2]);l=idx.get(i);r=idx.get(i+1)
            if abs(d-e)<2 or l is not None and r is not None:continue
            a1=list(a)
            if l is not None or r is not None:
                h,n0,t,mv=(l,i,i+1,e) if l is not None else (r,i+1,i,d)
                c=src[anchors[h]][mv];v=par(7-mv-c)
                if c!=ct[n0][mv] or v not in signs(h,mv,True):continue
                if (1 if l is None else -1)*v*den(t,mv)<=0:continue
                a1[h]=t
            else:
                x=[v*den(i,d) for v in signs(j,d)];y=[v*den(i+1,e) for v in signs(j,e)]
                if not any(a>b or a==b!=0 for a in x for b in y):continue
                if max(d,e)>k:
                    h=i if d>k else i+1;stat=max(d,e);mv=min(d,e);r0=info(w)[0][stat][ct[h][stat]];c=src[r0][mv]
                    if ct[h][mv]!=c or par(7-mv-c) not in signs(j,mv):continue
            v=s[:i]+s[i+1]+s[i]+s[i+2:]
            if v in known:return 0
            if v in full:nxt.append((v,tuple(a1)))
        for v in nxt:
            if v not in seen:seen.add(v);q.append(v)
    return len(seen)
