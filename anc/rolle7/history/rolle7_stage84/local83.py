"""Restrict a homogeneous linear system to a contiguous block of gaps."""
from gaps82 import sums,ratio,key,means,triple
def local(w,l,h,S,A,B,wide=0):
    assert 0<=A<B<=27
    if A==0 and B==27:
        for v in means(w):
            yield v
            yield [-a for a in v]
    for y,terms,signs in sums(w):
        if not A<=y<=B:continue
        xs=sorted(x for x,c in terms if A<=x<=B)
        bs=[max((i for i in xs if i<y),default=None),min((i for i in xs if i>y),default=None)]
        for b in bs:
            if b is None:continue
            av=[ratio(y,b,x,l,h,S) for x,c in terms]
            if None in av:continue
            for sg in signs:
                v=[0]*28;t=0
                for (x,c),(a,e) in zip(terms,av):
                    c*=sg
                    if not A<=x<=B:
                        t+=c*(e if c>0 else a)*S
                        continue
                    if c<0:a=e=(a+e)//2
                    t+=c*(a+e)*S
                    v[x]-=c*a*e*(1 if x>y else -1)
                v[b]+=t*(1 if b>y else -1)
                v[y]=-sum(v)
                z=0;ans=[]
                for x in v[A:B]:
                    z-=x;ans.append(z)
                yield ans
    for i in range(A,B-1):
        for j in range(i+1,B):
            for k in range(j+1,B+1):
                if not ((i==A and k==B) or i+1==j==k-1 or wide and (i==A or k==B)):continue
                q=key(i,j,k)
                if l[q]:yield triple(i,j,k,l[q],1,S)[A:B]
                if h[q]<S:yield triple(i,j,k,h[q],-1,S)[A:B]
