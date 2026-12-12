"""Directed continuations obtained by adding a linear polynomial with a fixed zero."""
from path57 import *
def nexts(w,cut,sg):
    high=0;end=False;near=[];N=len(w)
    for i,c in enumerate(w):
        if c>'1':high+=1;continue
        if c=='0' and i+2<N and w[i:i+3]=='010':
            # At a double zero the local minimum must rise, or the local maximum fall.
            s=(-1)**w[i+2:].count('2');end|=high==cut or sg*s*(1 if high>cut else -1)>0
        for step in (-1,1):
            j=i+step
            if j<0 or j>=N or int(w[j])<int(c)+2:continue
            if c=='0':
                rank=high-int(step<0);f=1 if rank>=cut else -1
                vel=-sg*f*(-1)**w[i+1:].count('0')
            else:vel=-sg*(-1)**w[i+1:].count('2')
            if vel==step:
                l,r=sorted((i,j));near.append(w[:l]+w[r]+w[l]+w[r+1:])
    return end,near
def closure2(ws):
    known=positives();full=known|ws|{w[::-1] for w in ws};removed=set()
    while True:
        bad=set()
        for cut in range(16):
            for sg in (-1,1):
                @lru_cache(None)
                def visit(w):
                    if w in known:return True
                    end,adj=nexts(w,cut,sg);return end or any(v in full and visit(v) for v in adj)
                for w in ws-removed:
                    if not visit(w) or not visit(w[::-1]):bad.add(w)
        if not bad:return removed
        removed.update(bad);full-=bad|{w[::-1] for w in bad}
if __name__=='__main__':
    d=WORK/'tilt';d.mkdir(exist_ok=True)
    b=closure2(set(pending()));(d/'words').write_text('\n'.join(sorted(b)));print(len(b))
