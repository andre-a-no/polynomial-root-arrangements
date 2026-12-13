"""Linear perturbation preserving a distinguished zero, including its rank exchanges."""
from path57 import *
def nexts(w,rank,sg):
    roots=[i for i,c in enumerate(w) if c=='0'];r=roots[rank];other=[];end=False
    for i,c in enumerate(w):
        if c>'1':continue
        if c=='0' and w[i:i+3]=='010':
            if r in (i,i+2):
                k=rank if r==i else rank-1 # rank in Q of the other zero
                v=-sg*(-1)**(5-k)
                if (r==i and v<0) or (r==i+2 and v>0):other.append((w,rank+(1 if r==i else -1)))
            else:
                curvature=(-1)**w[i+2:].count('2');end|=sg*(1 if i>r else -1)*curvature>0
        if i==r:continue
        vel=(-sg*(1 if i>r else -1)*(-1)**w[i+1:].count('0') if c=='0' else -sg*(-1)**w[i+1:].count('2'))
        j=i+vel
        if 0<=j<len(w) and int(w[j])>=int(c)+2:
            l,h=sorted((i,j));other.append((w[:l]+w[h]+w[l]+w[h+1:],rank))
    return end,other
def close(ws):
    known=positives();full=known|ws|{w[::-1] for w in ws};removed=set()
    while True:
        bad=set()
        for sg in (-1,1):
            @lru_cache(None)
            def visit(w,r):
                if w in known:return True
                end,adj=nexts(w,r,sg);return end or any(v in full and visit(v,s) for v,s in adj)
            for w in ws-removed:
                if any(not visit(w,r) for r in range(7)) or any(not visit(w[::-1],r) for r in range(7)):bad.add(w)
        if not bad:return removed
        removed.update(bad);full-=bad|{w[::-1] for w in bad}
if __name__=='__main__':
    d=WORK/'pivot';d.mkdir(exist_ok=True);removed=close(set(pending()));(d/'words').write_text('\n'.join(sorted(removed)));print(len(removed))
