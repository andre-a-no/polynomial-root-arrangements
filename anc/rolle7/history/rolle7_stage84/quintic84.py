"""Symmetric normalization at two consecutive zeros of the third derivative."""
from controls80 import middle,jet,offset,BASIS,bern,system,controls,signature
def quintic(w,l,h,S,mode="quintic"):
    i0=0 if mode=='quintic' else 1
    a,b=[i for i,c in enumerate(w) if c=='3'][i0:i0+2]
    if i0:
        assert mode=='middle5' and w.index('5')<a<b<w.rindex('5')
    else:assert b<w.index('5')<w.index('6')
    sign=1-2*i0
    ref=(0,25*sign,0,-10*sign,0,sign)
    basis=BASIS[:3]+((0,0,0,0,-5,0,1),(0,0,0,-35,0,0,0,1))
    assert all(jet(p,3,x)==0 for p in (ref,)+basis for x in (-1,1))
    assert jet(ref,5,0)==sign and all(jet(p,5,0)==0 for p in basis)
    z=w.index('6')
    q=offset(sorted((a,b,z)))
    L,H=l[q],h[q]
    ans=[[(0,0,0,0,1)]]
    if z>b:
        ans=[[(0,0,0,-1,0)]]+ans+[[(0,0,0,L,7*(2*S-L)+1)],[(0,0,0,-H,-7*(2*S-H)+1)]]
    elif z<a:
        L,H=S-H,S-L
        ans.extend([[(0,0,0,1,0)],[(0,0,0,-L,7*(2*S-L)+1)],[(0,0,0,H,-7*(2*S-H)+1)]])
    else:
        ans.extend([[(0,0,0,-S,7*(S-2*L)+1)],[(0,0,0,S,7*(2*H-S)+1)]])
    for k,box in enumerate(middle(w,l,h,S,a,b)):
        if not box:continue
        i=int(w[k])
        if i>5:continue
        a0,b0=box
        for j,s in enumerate(signature(w,k)[:6]):
            if not s:continue
            u,terms=system(i,j,ref,basis)
            x,y=bern(u,a0,b0,S)
            if x<=0<=y:continue
            factor=s if x>0 else -s
            degree=max(map(len,terms))-1
            if degree<0:continue
            pts=zip(*(controls(poly,a0,b0,S,degree) for poly in terms))
            ans.append([tuple(factor*v for v in point) for point in pts])
    return ans

refs={'unit':(0,-19,0,39,0,-21,0,1),'third':(0,0,0,3773,0,-756,0,36)}
def refrows(w,l,h,S,mode):
    from tangent import bounds
    ref=refs[mode]
    assert ref[7]>0 and ref[6]==0 and ref[5]==-21*ref[7]
    ans=[]
    for k,(a,b) in enumerate(bounds(w,l,h,S)):
        i=int(w[k])
        for j,s in enumerate(signature(w,k)[:7]):
            if not s:continue
            u,terms=system(i,j,ref,BASIS)
            x,y=bern(u,a,b,S)
            if x<=0<=y:continue
            factor=s if x>0 else -s
            degree=max(map(len,terms))-1
            if degree<0:continue
            pts=zip(*(controls(poly,a,b,S,degree) for poly in terms))
            ans.append([tuple(factor*v for v in point) for point in pts])
    if mode not in ('unit','double3'):ans.extend(ratios_at_zero(w,l,h,S,ref))
    return ans

from math import isqrt
from tangent import bounds as boxes
def triplepair(w,l,h,S):
    ref=(0,0,3,3,-7,-9,0,2)
    ans=[]
    E=1<<90
    q=isqrt(3*E**2//14)
    for k,(a1,b1) in enumerate(boxes(w,l,h,S)):
        a=(q*a1+min(0,a1))//E;b=-((-q*b1-max(0,b1))//E)
        i=int(w[k])
        for j,s in enumerate(signature(w,k)[:7]):
            if not s:continue
            u,terms=system(i,j,ref,BASIS)
            x,y=bern(u,a,b,S)
            if x<=0<=y:continue
            factor=s if x>0 else -s
            degree=max(map(len,terms))-1
            if degree<0:continue
            pts=zip(*(controls(poly,a,b,S,degree) for poly in terms))
            ans.append([tuple(factor*v for v in point) for point in pts])
    return ans

from gaps82 import ratio
from math import comb
from tangent import REF

refs.update({'common3':(0,0,0,189*525,0,-21*34**2,0,34**2),'root5':(0,0,0,20,0,-21,0,1),'root4':(0,0,0,54,0,-21,0,1),'stat5':(0,0,0,98,0,-63,0,3),'double3':(0,-9261,0,4410,0,-672,0,32),'projected':REF})

def ratios_at_zero(w,l,h,S,ref):
    z=w.index('6')
    sign=signature(w,z)
    one=w.index('5')
    def length(x):
        r=ratio(z,x,one,l,h,S)
        return S*8 if r is None else sum(r)
    for i in range(5):
        if ref[i]:continue
        for j in range(5):
            if i==j or ref[j]:continue
            u=[k for k,d in enumerate(w) if int(d)==i]+[one]*max(0,i-j)
            v=[k for k,d in enumerate(w) if int(d)==j]+[one]*max(0,j-i)
            a,b=comb(7,i),comb(7,j)
            for x,y in zip(sorted(u,key=length),sorted(v,key=length),strict=True):
                iv=ratio(z,x,y,l,h,S)
                if iv is None:break
                a*=iv[1];b*=S
            else:
                r=[0]*5
                r[j]=sign[j]*(S*a//b+1)
                r[i]=-sign[i]*S
                yield [tuple(r)]
