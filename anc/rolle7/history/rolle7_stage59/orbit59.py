from collections import deque
from functools import lru_cache
from base59 import families
from graphcheck58 import info

@lru_cache(None)
def tails():return {r['tail'] for r in families()}

def reach(start,rank,known,full,cuts,getproof=False):
    mode='polar' if rank<0 else 'root'
    seen={(start,rank)};queue=deque(seen);walls={}
    while queue:
        s,r=queue.popleft()
        if (r<0 or r==6) and s.endswith('6543210') and s[:21] in tails():return 0,[]
        pos=info(s)[0][0][r] if r>=0 else -1
        moves=[]
        if pos>=0 and s[pos:pos+3]=='010':moves.append((s,r+1))
        for i in range(27):
            d,e=map(int,s[i:i+2])
            if abs(d-e)<2:continue
            if (r<0 and d==0) or (r>=0 and ((d==0 and i!=pos) or (e==0 and i+1==pos))):continue
            other=s[:i]+s[i+1]+s[i]+s[i+2:]
            if other not in known and other not in full:continue
            key=(s,i,r)
            if key in cuts:
                if getproof:walls[key]=cuts[key]
                continue
            if other in known:return 0,[]
            moves.append((other,r))
        for state in moves:
            if state not in seen:seen.add(state);queue.append(state)
    return len(seen),[[s,i,r,j] for (s,i,r),j in sorted(walls.items())]

def readcuts(wdir):
    out={}
    for s,i,span,mark,t in map(str.split,(wdir/'polarwalls').read_text().splitlines()):
        if span=='1':out[s,int(i),-1]=int(mark)
    for s,i,r,t in map(str.split,(wdir/'movewalls').read_text().splitlines()):
        if int(t)&1:out[s,int(i),int(r)]=int(r)
    return out

def find(known,rem,cuts):
    av=rem|{w[::-1] for w in rem};out={}
    for w in sorted(rem):
        for s in [w,w[::-1]]:
            for rank in [-1,0,6,1,5,2,4,3]:
                n,records=reach(s,rank,known,av,cuts,True)
                if n:
                    out[w]=[['orbit',int(s!=w),rank,records],n];break
            if w in out:break
    return out
if __name__=='__main__':
    from base59 import *
    k,base=dataset();hits=find(k,base,readcuts(WORK))
    print(len(hits),'of which projective',sum(p[2]<0 for p,n in hits.values()),flush=True)
    (WORK/'orbit0.json').write_text(json.dumps(hits))

def verify(w,proof,known,full):
    from cutcheck59 import cert
    typ,side,rank,records=proof
    assert typ=='orbit' and side in (0,1) and -1<=rank<7
    cuts={}
    for s,i,r,j in records:
        assert (r==-1)==(rank==-1) and -1<=r<7
        assert cert(s,i,r,j), (s,i,r,j)
        cuts[s,i,r]=j
    count,used=reach(w[::-1] if side else w,rank,known,full,cuts,True)
    assert used==records
    return count
