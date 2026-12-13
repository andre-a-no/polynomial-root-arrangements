"""Two roots of D2 and the central root of D4. See README for the elimination."""
from fractions import Fraction as Q
from tangent import bounds,signature

def two(w,l,h,S):
    a,mid,b=[k for k,d in enumerate(w) if d=='2'][1:4]
    z=w.index('6')
    c=[k for k,d in enumerate(w) if d=='4'][1]
    if not (a<z<b and signature(w,a)[0]==signature(w,b)[0]==1
            and signature(w,z)[0]==signature(w,c)[2]==-1):return 0
    sg=1 if c>z else -1
    B=list(bounds(w,l,h,S))
    A,D=[Q(-x,S) for x in B[a][::-1]]
    E,F=[Q(x,S) for x in B[b]]
    if min(A,E)<=0:return 0
    C=max(abs(Q(x,S)) for x in B[c])
    T=max(D,F)
    # t=-ab>0, s=a+b, r=s^2, v=c^2. The bounds below enclose U,V,X,Y.
    def check(i,j,n):
        M=min(max(abs(E-D),abs(F-A)),T-i/T)
        R=M**2
        L=C**2
        if i<=C*(C+M):return 0
        u=238*i-46*j*j-6*R**2+min(0,49-38*j)*R
        U=238*j-46*i*i+max(0,49-38*i)*R
        v=(105-35*L)*5*i
        V=105*(R+5*j)
        x=10-R-2*j-L
        X=10-2*i
        y=i+20-9*L
        Y=j+20+R
        if min(u,v,x,y)>0 and (v*x>U*Y if sg==1 else V*X<u*y):return 1
        if not n:return 0
        m=(i+j)/2
        k=check(i,m,n-1)
        if not k:return 0
        p=check(m,j,n-1)
        return k+p if p else 0
    return check(A*E,D*F,12)
