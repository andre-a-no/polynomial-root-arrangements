"""Outer linear relaxations in the 27 consecutive gaps."""
from itertools import combinations
def key(i,j,k):return (i*28+j)*28+k
def ratio(y,b,x,l,h,S):
    # S*|b-y|/|x-y|, outward bounds
    if b==x:return S,S
    if (b<y)==(x<y):
        q=key(*sorted([x,y,b]))
        a,c=(l[q],h[q]) if y<b else (S-h[q],S-l[q])
        if abs(b-y)<abs(x-y):return a,c
        if a==0:return None
        return S*S//c,(S*S+a-1)//a
    q=key(min(x,b),y,max(x,b))
    a,c=(l[q],h[q]) if b<y else (S-h[q],S-l[q])
    if c==S:return None
    return S*S//(S-a)-S,(S*S+S-c-1)//(S-c)-S
def roots(w):return [[j for j,d in enumerate(w) if int(d)==7-n] for n in range(8)]
def sums(w):
    r=roots(w)
    for n in range(2,8):
        for y in range(r[n][0],r[n][-1]+1):
            eq=y in r[n-1] or y in r[n]
            own=y in r[n]
            signs=[1,-1] if eq else [(-1)**sum(x>y for x in r[n]+r[n-1])]
            terms=[(x,(2 if own else 1)*(1 if x<y else -1)) for x in r[n] if x!=y]
            if own:terms+=[(x,(-1 if x<y else 1)) for x in r[n-1]]
            if min(t for _,t in terms)<0<max(t for _,t in terms):
                yield y,terms,signs
def row(y,b,terms,sg,l,h,S,k=1,den=2):
    # Upper bound on D^2 * sum c_i/d_i, D=|x_b-x_y|
    v=[0]*28;t=0
    for x,c in terms:
        c*=sg
        iv=ratio(y,b,x,l,h,S)
        if iv is None:return
        a,e=iv
        if c<0:
            a=e=a+(e-a)*k//den
        t+=c*(a+e)*S
        v[x]-=c*a*e*(1 if x>y else -1)
    v[b]+=t*(1 if b>y else -1)
    v[y]=-sum(v)
    u=0;ans=[]
    for a in v[:-1]:
        u-=a;ans.append(u)
    return ans
def means(w):
    r=roots(w)
    for n in range(2,8):
        yield [sum(i>j for i in r[n])-n*(r[1][0]>j) for j in range(27)]
def rows(w,l,h,S,mode=0):
    for v in means(w):
        yield v
        yield [-a for a in v]
    for y,terms,signs in sums(w):
        xs=sorted(x for x,c in terms)
        bs=[max((i for i in xs if i<y),default=None),min((i for i in xs if i>y),default=None)]
        for b in (xs if mode==1 else bs):
            if b is None:continue
            for sg in signs:
                v=row(y,b,terms,sg,l,h,S)
                if v:yield v
def triple(i,j,k,t,sg,S):
    assert 0<=i<j<k<28 and sg in (-1,1)
    return [0]*i+[sg*(S-t)]*(j-i)+[-sg*t]*(k-j)+[0]*(27-k)
def extra(w,l,h,S,mode):
    for i,j,k in combinations(range(28),3):
        if mode<3 and not ((i==0 and k==27) or (i+1==j and j+1==k)):continue
        q=key(i,j,k)
        if l[q]:yield triple(i,j,k,l[q],1,S)
        if h[q]<S:yield triple(i,j,k,h[q],-1,S)
