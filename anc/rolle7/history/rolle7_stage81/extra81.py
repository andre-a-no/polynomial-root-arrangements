"""Regression tests for the two-anchor comparison and signed constraints."""
from pathlib import Path
import json
from itertools import combinations
from tangent import derivative,multiply
from controls80 import offset,jet
from mirror81 import mirror

def check(roots,Q,boxes):
    w=''.join(str(d) for a,b,d in boxes)
    S=1<<24
    a,b=[i for i,d in enumerate(w) if d=='2'][:2]
    assert b<w.index('6')
    points=[2*(x+y) for x,y,d in boxes]
    origin,width=(points[a]+points[b])//2,(points[b]-points[a])//2
    p=[3]
    for x in roots:p=multiply(p,[origin-4*Q*x,width])
    p[2]=-6*p[4]-15*p[6]
    p[3]=(-10*p[5]-21*p[7])//3
    assert jet(p,2,1)==jet(p,2,-1)==0 and p[6]<0
    def value(x,d):
        return sum(t*x**i*width**(7-d-i) for i,t in enumerate(derivative(p,d)))
    zones=[]
    for i,pt in enumerate(points):
        rad=1
        while rad<width:
            left,right=pt-origin-rad,pt-origin+rad
            if value(left,int(w[i]))*value(right,int(w[i]))<0:break
            rad*=2
        else:raise ArithmeticError((w,i))
        assert not zones or zones[-1][1]<left
        zones.append((left,right))
    l=[0]*(28**3);h=[S]*(28**3)
    for i,j,k in combinations(range(28),3):
        q=offset((i,j,k))
        x,y=zones[i];u,v=zones[j];r,s=zones[k]
        l[q]=S*(u-y)//(s-x)
        h[q]=min(S,(S*(v-x)+r-y-1)//(r-y))
    rows=mirror(w,l,h,S,['anchored',1,2,a,b])
    delta=[p[1],p[5],p[7]]
    for j,r in enumerate(rows):
        assert max(sum(a*b for a,b in zip(v,delta,strict=True)) for v in r)>0,(w,j)
    return len(rows)

def test():
    count=rows=0
    for roots,Q,boxes in json.loads((Path(__file__).parent/'results/controls.json').read_text()):
        for x,t in ((roots,boxes),([-v for v in roots[::-1]],[(-b,-a,d) for a,b,d in boxes[::-1]])):
            rows+=check(x,Q,t);count+=1
    assert count==32 and rows>count
    return count,rows
if __name__=='__main__':print(test())
