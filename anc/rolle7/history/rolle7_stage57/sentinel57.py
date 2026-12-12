"""Retain the position of the fixed zero of a linear perturbation in every state."""
from path57 import *
def nexts(s,sg):
    near=[];end=False;a=s.index('X')
    for j,d in enumerate(s):
        if d not in '01':continue
        if d=='0' and s[j:j+3]=='010':
            end|=sg*(1 if j>a else -1)*(-1)**s[j+2:].count('2')>0
        v=-sg*((1 if j>a else -1)*(-1)**s[j+1:].count('0') if d=='0' else (-1)**s[j+1:].count('2'))
        k=j+v
        if not 0<=k<len(s):continue
        other=s[k]
        if (other=='X' and d=='1') or (other!='X' and int(other)>=int(d)+2):
            l,r=sorted((j,k));near.append(s[:l]+s[r]+s[l]+s[r+1:])
    return end,near
def closure(ws):
    known=positives();full=known|ws|{w[::-1] for w in ws};removed=set()
    while True:
        bad=set()
        for sg in (-1,1):
            @lru_cache(None)
            def visit(s):
                if s.replace('X','') in known:return True
                end,adj=nexts(s,sg);return end or any(v.replace('X','') in full and visit(v) for v in adj)
            for w in ws-removed:
                if any(not visit(w[:i]+'X'+w[i:]) for i in range(29)):bad.add(w)
        if not bad:return removed
        removed.update(bad);full-=bad|{w[::-1] for w in bad}
if __name__=='__main__':
    d=WORK/'sentinel';d.mkdir(exist_ok=True);removed=closure(set(pending()));(d/'words').write_text('\n'.join(sorted(removed)));print(len(removed))
