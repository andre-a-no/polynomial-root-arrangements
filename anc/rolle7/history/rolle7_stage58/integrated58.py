"""Sign tables for anchored repeated integrals of a nonnegative product."""
from itertools import permutations,product
from pathlib import Path
import json
def parity(n):return (-1)**n
def configurations():
    out=[]
    for base in [(2,),(4,),(6,),(2,2),(2,4),(4,2),(2,2,2)]:
        def choices(parts):
            if parts:yield parts
            if len(parts) and parts[0]%2:return
            for b in range(1,8-sum(base)-sum(parts)):yield from choices((b,)+parts)
        for parts in choices(()):
            for order in permutations(range(len(base)+len(parts))):
                if any(order[len(parts)+i]>order[len(parts)+i+1] for i in range(len(base)-1)):continue
                for sign in ([1] if sum(base)+sum(parts)==7 else [-1,1]):out.append([list(parts),list(base),list(order),sign])
    return out
def table(parts,base,order,g):
    m=len(order);k=sum(parts)+sum(base);bottom=sum(parts);high=order[len(parts):]
    assert 1<=k<=7 and len(order)==len(parts)+len(base) and sorted(order)==list(range(m))
    assert parts and min(parts)>0 and all(p%2==0 for p in parts[1:]) and base and all(b>0 and b%2==0 for b in base)
    assert sorted(high)==high and g in (-1,1) and (k<7 or g==1)
    def speeds(j,d,at):
        if d>k:return (0,0)
        if d<bottom:
            h=0
            for p,r in zip(parts,order):
                h+=p
                if d<h:
                    if at and j==r:return (0,0)
                    sg=-g*(parity(h-d) if (j<r if at else j<=r) else 1);return sg,sg
        deg=d-bottom;num=sum(base)-deg
        left=sum(p for p,r in zip(base,high) if r<j)
        # For an open sector j, the anchors indexed <j lie to its left.
        if at and j in high:
            exp=base[high.index(j)]
            if deg<exp:return (0,0)
            lo=max(0,left-(deg-exp));hi=min(num,left)
        else:
            lo=max(left-deg,sum(max(0,p-deg) for p,r in zip(base,high) if r<j));hi=min(left,num-sum(max(0,p-deg) for p,r in zip(base,high) if r>=j))
        if lo==hi:return (-g*parity(num-lo),)*2
        return (-1,1)
    return k,m,speeds
def make(out):
    data=configurations();rows=[]
    for j,(parts,bases,order,sg) in enumerate(data):
        k,m,sp=table(parts,bases,order,sg);z=[f'I{j}',k,m]
        for s in range(m+1):
            for d in range(7):z.extend(sp(s,d,False))
        for s in range(m):
            for d in range(7):z.extend(sp(s,d,True))
        rows.append(' '.join(map(str,z)))
    (out/'integrals.json').write_text(json.dumps(data));(out/'integrals.dat').write_text('\n'.join(rows)+'\n');print(len(data))
if __name__=='__main__':make(Path(__file__).resolve().parent.parent/'w58')
