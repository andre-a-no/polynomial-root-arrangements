"""Finite perturbation obstructions. Search in C++ and exact, independent replay in Python."""
from base57 import *
from path57 import positives
from pivot57 import nexts as fixed_next
from collections import deque
import subprocess

def free_next(s,k,sg):
    a=s.index('X')
    def side(j):return 1 if j>a else -1
    def parity(d,j):return (-1)**s[j+1:].count(str(d))
    def velocity(j):
        if s[j]=='X' or int(s[j])>k:return 0
        d=int(s[j])
        return -sg*side(j)**(k-d)*parity(d+1,j)
    end=any(s[j:j+3]=='010' and sg*side(j)**k*parity(2,j)>0 for j in range(len(s)-2))
    successors=[]
    for i,(l,r) in enumerate(zip(s,s[1:])):
        if 'X' in (l,r):
            if str(k) not in (l,r):continue
        elif abs(int(l)-int(r))<2:continue
        u,v=velocity(i),velocity(i+1)
        if u>v or u==v!=0:successors.append(s[:i]+r+l+s[i+2:])
    return end,successors

def reach(w,kind,k,i,sg,known,full):
    if kind=='double':
        from double57 import reach as double
        return double(w,i,sg,known,full)
    if kind=='derivative':
        from derpath57 import reach as derived
        return derived(w,k,sg,known,full)
    fixed=kind=='pivot'
    start=(w,i) if fixed else w[:i]+'X'+w[i:]
    queue=deque([start]);seen={start}
    while queue:
        v=queue.popleft()
        end,neighbors=fixed_next(*v,sg) if fixed else free_next(v,k,sg)
        if end:return 0
        for z in neighbors:
            ww=z[0] if fixed else z.replace('X','')
            if ww in known:return 0
            if ww in full and z not in seen:seen.add(z);queue.append(z)
    return len(seen)

def find_waves(pending_words, exe):
    known=positives();ws=set(pending_words);waves=[]
    while True:
        full=ws|{w[::-1] for w in ws}
        data='\n'.join([f'{len(known)} {len(ws)}',*sorted(known),*sorted(ws)])+'\n'
        out=subprocess.check_output([exe],input=data,text=True)
        wave={w:['free',int(k),int(i),int(g),int(n)] for w,k,i,g,n in (s.split() for s in out.splitlines())}
        # Search the root-preserving specialization separately. The two orientations
        # are equivalent after reflection and switching the sign when necessary.
        from functools import lru_cache
        for sg in (-1,1):
            @lru_cache(None)
            def visit(w,r):
                if w in known:return True
                end,adj=fixed_next(w,r,sg)
                return end or any((v in known or v in full) and visit(v,s) for v,s in adj)
            for w in sorted(ws-wave.keys()):
                for i in range(7):
                    if not visit(w,i):
                        n=reach(w,'pivot',1,i,sg,known,full)
                        assert n>0
                        wave[w]=['pivot',1,i,sg,n];break
        for w in sorted(ws-wave.keys()):
            for m in (4,5,6):
                for sg in (-1,1):
                    n=reach(w,'derivative',m,0,sg,known,full)
                    if n:
                        wave[w]=['derivative',m,0,sg,n];break
                if w in wave:break
        extra=subprocess.check_output([exe.parent/'double'],input=data,text=True)
        for line in extra.splitlines():
            w,p,q,i,j,g,n=line.split()
            wave.setdefault(w,['double',int(p)+int(q),list(map(int,(p,q,i,j))),int(g),int(n)])
        if not wave:return waves
        waves.append(wave);ws-=wave.keys()
        print('graph wave',len(waves),len(wave),flush=True)

def replay_waves(words,waves,known=None):
    known=positives() if known is None else known
    ws=set(words);out=set()
    for wave in waves:
        full=ws|{w[::-1] for w in ws}
        assert wave and set(wave)<=ws
        for w,(kind,k,i,g,n) in wave.items():
            assert kind in ('pivot','free','derivative','double') and 1<=k<=7 and g in (-1,1) and (k<7 or g==1)
            if kind=='double':
                p,q,a,b=i
                assert (p,q) in ((1,1),(1,2),(2,1),(2,2),(1,3),(3,1),(2,3),(3,2),(3,3),(1,6),(6,1),(2,5),(5,2),(3,4),(4,3),(1,4),(4,1),(1,5),(5,1),(2,4),(4,2)) and p+q==k and 0<=a<=b<=28
            else:assert (k==1 and 0<=i<7) if kind=='pivot' else 0<=i<=28
            if kind=='derivative':assert k in (4,5,6) and i==0
            assert n>0 and reach(w,kind,k,i,g,known,full)==n,(w,kind,k,i,g)
        out.update(wave);ws-=wave.keys()
    return out
if __name__=='__main__':
    exe=WORK/'powers';subprocess.run(['g++','-O2','-std=c++17',ROOT/'pathpower57.cpp','-o',exe],check=True)
    subprocess.run(['g++','-O2','-std=c++17',ROOT/'pathdouble57.cpp','-o',WORK/'double'],check=True)
    words=set(pending())-{s.split()[0] for s in (WORK/'passed').read_text().splitlines()}
    waves=find_waves(words,exe);replay_waves(words,waves);(WORK/'waves.json').write_text(json.dumps(waves))
