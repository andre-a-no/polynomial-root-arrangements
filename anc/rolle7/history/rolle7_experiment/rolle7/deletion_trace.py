"""Sufficient parent-order comparisons for every root-deletion bound.

The comparisons returned with a bound replay its sign proof on any parent
word satisfying them. This makes joint-factor certificates usable as cores.
"""
from .quadratic import ordering
from .deletion_order import deletion_bounds

def traced_bounds(w,k):
    order=ordering(w);pos=[[i for i,c in enumerate(w) if c==str(j)] for j in range(7)];r=pos[0][k]
    bounds=[[[x,x] for i,x in enumerate(pos[0]) if i!=k]]
    proofs=[[[set(),set()] for i in range(6)]]
    def edge(a,b):
        if not a<b:raise ValueError('Nonpositive proof comparison')
        return (order[a],order[b])
    def signp(d,x):
        row=pos[d]
        if x in row:return 0,set()
        left=[z for z in row if z<x];right=[z for z in row if z>x];proof=set()
        if left:proof.add(edge(left[-1],x))
        if right:proof.add(edge(x,right[0]))
        return (-1)**len(right),proof
    for j in range(1,6):
        bounds.append([[a,b] for a,b in zip(pos[j],pos[j][1:])]);proofs.append([[set(),set()] for _ in bounds[j]])
        m=6-j
        for x in range(28):
            if x==r:known,proof=signp(j+1,x)
            else:
                prev=bounds[j-1];pr=proofs[j-1];proof=set()
                if any(a==b==x for a,b in prev):s=0
                elif any(a<x<b for a,b in prev):continue
                else:
                    right=0
                    for h,(a,b) in enumerate(prev):
                        if b<=x:
                            proof |= pr[h][1]
                            if b<x:proof.add(edge(b,x))
                        else:
                            right+=1;proof |= pr[h][0]
                            if a>x:proof.add(edge(x,a))
                    s=(-1)**right
                t,tp=signp(j,x)
                if t==0:known=-s
                elif s==0 or s*t<0:known=t
                else:continue
                proof |= tp;known *= 1 if x>r else -1;proof.add(edge(min(r,x),max(r,x)))
            left=sum(b<=x for a,b in bounds[j]);inside=[i for i,(a,b) in enumerate(bounds[j]) if a<x<b]
            if inside:
                i=inside[0];proof.add(edge(pos[j][i],x));proof.add(edge(x,pos[j][i+1]))
                side=0 if known==(-1)**(m-left) else 1
                bounds[j][i][side]=x;proofs[j][i][side]=proof
            elif known!=(-1)**(m-left):raise ValueError('Combinatorial conflict')
    if bounds!=deletion_bounds(w,k):raise ValueError('Traced and untraced bounds differ')
    return bounds,proofs

def joint_core(word,certificate):
    from .joint_factors import model,verify
    verify(word,certificate);rows,base,gaps,indices,d=model();order=ordering(word);proofs={i:set() for i in base}
    def add(i,proof):
        if i not in proofs or len(proof)<len(proofs[i]):proofs[i]=proof
    for a,b in zip(order,order[1:]):add(gaps[a,b],{(a,b)})
    for k in range(7):
        bounds,trace=traced_bounds(word,k)
        for j in range(1,6):
            for i,(lo,hi) in enumerate(bounds[j]):
                add(indices[k,j,i,order[lo],0],trace[j][i][0]);add(indices[k,j,i,order[hi],1],trace[j][i][1])
    result=set()
    for i,a in certificate:result |= proofs[i]
    return sorted(result)
