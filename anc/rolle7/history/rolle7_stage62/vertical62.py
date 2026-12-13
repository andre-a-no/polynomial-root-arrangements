"""Classify words whose vertical translates cannot reach a critical level."""
from collections import deque
from functools import lru_cache

@lru_cache(maxsize=30000)
def transitions(w, direction):
    assert direction in (-1,1)
    sign=-1
    swaps=[]
    for i,c in enumerate(w):
        if c=='0':
            sign=-sign
            continue
        if sign*direction>=0:
            continue
        if c=='1':
            if i and i+1<len(w) and w[i-1]==w[i+1]=='0':
                return True,()
        else:
            for j in (i-1,i+1):
                if 0<=j<len(w) and w[j]=='0':
                    a,b=sorted((i,j))
                    swaps.append(w[:a]+w[b]+w[a]+w[b+1:])
    return False,tuple(swaps)

def replay(w,p,known,full):
    kind,g=p
    assert kind=='vertical' and w in full
    todo=deque([w]);seen={w}
    while todo:
        s=todo.popleft();exit_possible,neighbors=transitions(s,g)
        if exit_possible:return 0
        for other in neighbors:
            if other in known:return 0
            if other in full and other not in seen:
                todo.append(other);seen.add(other)
    return len(seen)

def find(known,rem):
    full=rem|{w[::-1] for w in rem}
    answer={}
    for s in sorted(rem):
        for g in (-1,1):
            p=['vertical',g];n=replay(s,p,known,full)
            if n:
                answer[s]=[p,n];break
    return answer
