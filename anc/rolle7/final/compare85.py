"""Extra polynomial comparisons in symmetric derivative coordinates."""
from controls80 import BASIS,jet,signature,system,bern,controls,middle
from quintic84 import quintic
refs85={'outer':(108,0,-72,0,15,0,-1),'inner':(81,0,-63,0,15,0,-1),'three':(0,-9,0,10,0,-1)}
def setup(w,mode):
    if mode=='three':
        a,b=[i for i,d in enumerate(w) if d=='3'][1:3]
        assert w.index('5')<a<b<w.rindex('5')
        basis=BASIS[:3]+((0,0,0,0,-5,0,1),(0,0,0,-35,0,0,0,1))
        g=3
    else:
        a,b,c=[i for i,d in enumerate(w) if d=='4']
        basis=BASIS[:4]+((0,0,0,0,0,-7,0,1),)
        g=4
    ref=refs85[mode]
    assert ref[g+2]==-1 and all(jet(p,g,x)==0 for p in (ref,)+basis for x in (-1,1))
    assert all(jet(p,g+2,0)==0 for p in basis)
    return ref,basis,a,b
def compare(w,l,h,S,mode):
    ref,basis,a,b=setup(w,mode)
    if mode=='three':
        n=3 if a<w.index('6')<b else 4
        ans=quintic(w,l,h,S,'middle5')[:n]
    else:ans=[[(0,0,0,0,1)]]
    for k,box in enumerate(middle(w,l,h,S,a,b)):
        if not box:continue
        L,H=box
        i=int(w[k])
        if i>=len(ref):continue
        for j,s in enumerate(signature(w,k)[:len(ref)]):
            if not s:continue
            u,terms=system(i,j,ref,basis)
            x,y=bern(u,L,H,S)
            if x<=0<=y:continue
            factor=s if x>0 else -s
            degree=max(map(len,terms))-1
            if degree<0:continue
            pts=zip(*(controls(poly,L,H,S,degree) for poly in terms))
            ans.append([tuple(factor*v for v in point) for point in pts])
    return ans
