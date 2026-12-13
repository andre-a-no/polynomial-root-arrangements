"""Products of two distinct distances in the logarithmic derivative test."""
from local83 import local
from gaps82 import sums,ratio,key,triple
def mixed(w,l,h,S,A,B,wide=0):
    yield from local(w,l,h,S,A,B,wide)
    for y,terms,signs in sums(w):
        if not A<y<B:continue
        X=[x for x,c in terms if A<=x<y]
        Z=[x for x,c in terms if y<x<=B]
        if not X or not Z:continue
        b=max(X);g=min(Z)
        av=[(ratio(y,b,x,l,h,S),ratio(y,g,x,l,h,S)) for x,c in terms]
        if any(a is None or t is None for a,t in av):continue
        for sg in signs:
            for rule in (0,1,2,3):
                v=[0]*28
                for (x,c),((a,e),(u,z)) in zip(terms,av):
                    c*=sg
                    left=(rule==0 or (rule==2 and x<y) or (rule==3 and x>y))
                    if not A<=x<=B:
                        if left:v[g]+=S*c*(e if c>0 else a)
                        else:v[b]-=S*c*(z if c>0 else u)
                        continue
                    p=a if left else e
                    q=z if (c>0)==left else u
                    v[g]+=S*c*p
                    v[b]-=S*c*q
                    v[x]-=c*p*q*(1 if x>y else -1)
                v[y]=-sum(v)
                z=0;ans=[]
                for x in v[A:B]:
                    z-=x;ans.append(z)
                yield ans
