"""Reconstruct nearby integer polynomials in each normalization and test all rows."""
from controls80 import extended,row6,SIX,TRIPLE,CLUSTER_REF,REF,offset
from tangent import derivative,multiply
from itertools import combinations
from collections import Counter
import json
from pathlib import Path

def check(w,roots,Q,boxes,mode,S):
    from mirror81 import mirror
    from quintic84 import refrows,quintic,refs
    from compare85 import refs85,compare
    original=mode
    if mode in refs85:mode='middle5' if mode=='three' else 'paired'
    if mode in refs or mode=='triplepair':mode='center'
    if mode=='mirror':mode='center'
    elif mode=='mirror6':mode='balanced'
    if mode in ('fullpaired','fullfive'):mode=mode[4:]
    if mode in ('quintic','middle5'):
        j=int(mode=='middle5')
        a,b=[i for i,c in enumerate(w) if c=='3'][j:j+2]
        if j and not w.index('5')<a<b<w.rindex('5'):return False
        if not j and not b<w.index('5'):return False
        sign=1-2*j
        ref=(0,25*sign,0,-10*sign,0,sign)
    elif mode in ('center','triple'):
        a,b=w.index('5'),w.rindex('5')
        ref=TRIPLE if mode=='triple' else REF
    elif mode=='six':
        a,b=w.index('4'),w.index('5')
        ref=SIX
    elif mode=='five':
        a=[i for i,d in enumerate(w) if d=='3'][1]
        b=[i for i,d in enumerate(w) if d=='4'][1]
        if b>w.index('6'):return False
        ref=(0,-25,0,10,0,-1)
    else:
        a,b,c=[i for i,d in enumerate(w) if d=='4']
        if mode=='full6' and b>w.index('6'):return False
        ref=CLUSTER_REF if mode=='paired' else SIX
    points=[2*(x+y) for x,y,d in boxes]
    origin,width=(points[b],points[b]-points[a]) if mode in ('six','five') else ((points[a]+points[b])//2,(points[b]-points[a])//2)
    raw=[1]
    for x in roots:raw=multiply(raw,[origin-4*Q*x,width])
    p=raw[:]
    if mode in ('quintic','middle5'):
        m=p[5]*sign
        p[4]=-5*p[6];p[3]=-10*p[5]-35*p[7]
        delta=[p[0],p[1]-m*ref[1],p[2],p[6],p[7]]
    elif mode in ('center','triple'):
        m=p[7];p[5]=-21*m;p[6]=0
        delta=[p[i]-m*ref[i] for i in range(5)]
    elif mode=='five':
        m=-p[5];p[4]=0;p[3]=10*m+20*p[6]-35*p[7]
        delta=[p[i]-m*ref[i] for i in range(3)]+[p[6],p[7]]
    else:
        m=-p[6]
        if mode=='six':
            p[5]=0;p[4]=15*m+35*p[7]
        else:
            p[5]=-7*p[7];p[4]=15*m
        delta=[p[i]-m*ref[i] for i in range(4)]+[p[7]]
    assert m>0 and p[7]>0
    # Test the adjusted polynomial itself, using disjoint intervals about the predicted roots.
    def value(x,d):
        return sum(t*x**i*width**(7-d-i) for i,t in enumerate(derivative(p,d)))
    zones=[]
    for i,pt in enumerate(points):
        rad=1
        while rad<width:
            left,right=pt-origin-rad,pt-origin+rad
            if value(left,int(w[i]))*value(right,int(w[i]))<0:break
            rad*=2
        else:raise ArithmeticError((w,i,mode))
        assert not zones or zones[-1][1]<left
        zones.append((left,right))
    l=[0]*(28**3);h=[S]*(28**3)
    for i,j,k in combinations(range(28),3):
        q=offset((i,j,k))
        x,y=zones[i];u,v=zones[j];r,s=zones[k]
        l[q]=S*(u-y)//(s-x)
        h[q]=min(S,(S*(v-x)+r-y-1)//(r-y))
    if original=='triplepair':
        from quintic84 import triplepair
        ref=(0,0,3,3,-7,-9,0,2)
        def positive(v):
            # 27 times coefficients of 2 P(sqrt(14/3)t) - p7 (sqrt(14/3))**7 R(t).
            a,b=0,0
            for i,c in enumerate(v):
                d=c*2*p[i]*14**(i//2)*3**(3-i//2)
                if i%2:b+=d
                else:a+=d
                b-=c*p[7]*14**3*ref[i]
            return (a>0 and (b>=0 or 3*a*a>14*b*b)) or (b>0 and (a>=0 or 14*b*b>3*a*a))
        assert all(any(positive(v) for v in group) for group in triplepair(w,l,h,S))
        return True
    if original in refs85:
        ref=refs85[original]
        delta=[p[i]-m*ref[i] for i in range(3 if original=='three' else 4)]+([p[6],p[7]] if original=='three' else [p[7]])
        rows=compare(w,l,h,S,original)
    elif original in refs:
        ref=refs[original]
        delta=[p[i]*ref[7]-p[7]*ref[i] for i in range(5)]
        rows=refrows(w,l,h,S,original)
    elif mode in ('quintic','middle5'):
        rows=quintic(w,l,h,S,original)
    elif original.startswith('mirror'):
        delta=[p[0],p[2],p[4]] if original=='mirror' else [p[1],p[3],p[7]]
        rows=mirror(w,l,h,S,original)
    elif original.startswith('full'):
        delta.append(m)
        rows=row6(w,l,h,S,original)
    else:rows=extended(w,l,h,S,mode)
    for j,r in enumerate(rows):
        assert max(sum(a*b for a,b in zip(v,delta,strict=True)) for v in r)>0,(w,mode,j)
    return True

def test():
    tally=Counter()
    for roots,Q,boxes in json.loads((Path(__file__).parent/'results/controls.json').read_text()):
        for x,t in ((roots,boxes),([-v for v in roots[::-1]],[(-b,-a,d) for a,b,d in boxes[::-1]])):
            w=''.join(str(d) for a,b,d in t)
            for mode in ('center','triple','six','five','paired','balanced','full6','fullpaired','fullfive','mirror','mirror6','quintic','middle5','unit','third','common3','root5','root4','stat5','double3','projected','triplepair','outer','inner','three'):
                if check(w,x,Q,t,mode,1<<24):tally[mode]+=1
    assert len(tally)==25,tally
    return dict(tally)
if __name__=='__main__':print(test())
