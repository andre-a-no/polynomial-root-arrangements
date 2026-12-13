"""Direct sign tests in the middle-third-derivative coordinates."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from controls80 import middle,signature
from itertools import product

# Convert samples f(j/n) for a polynomial of degree at most n to its
# Bernstein coefficients by forward differences at zero and Newton's formula.
def bern(vals):
    n=len(vals)-1
    t=[Q(0)]*(n+1)
    p=[Q(1)]
    for j in range(n+1):
        for i,v in enumerate(p):t[i]+=v*vals[0]
        vals=[b-a for a,b in zip(vals,vals[1:])]
        p=[(n*a-j*b)/Q(j+1) for a,b in zip([0]+p,p+[0])]
    return [sum(t[j]*Q(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]

def positive(f,a,b,c=0,d=0,steps=6):
    n=8
    rows=[bern([f(Q(a)+(b-a)*Q(i,n),Q(c)+(d-c)*Q(j,n)) for i in range(n+1)]) for j in range(n+1 if d!=c else 1)]
    if d!=c:rows=[bern(list(vals)) for vals in zip(*rows)]
    if min(map(min,rows))>0:return 1
    if not steps:return 0
    m=(a+b)/Q(2)
    s=positive(f,a,m,c,d,steps-1)
    t=positive(f,m,b,c,d,steps-1)
    return s+t if s and t else 0

def A(x):return x*(x*x-5)**2
def B(x):return x*(x**6-35*x**2+98)
def C(x,k):return x**6-5*x**4+14*x+k*(x*x-2*x)

@lru_cache(None)
def outer_signs():
    # r in [2,12/5], z>r and -L is the left D5 root, L>=21/10.
    L=Q(21,10);g=Q(221,100);end=Q(12,5)
    d=Q(175,10000)+Q(1134,100000)
    e=Q(525,1000);f=Q(756,100)
    P=lambda x:C(x,7)-25+e
    tests=[(lambda x,_:A(x)-d,2,g),
           (lambda x,_:6*L*(A(x)-d)+P(x),2,g),
           (lambda x,_:(42*x*L+21*L**2)*(A(x)-d)+7*x*P(x)-B(x)+f,2,g),
           (lambda x,_:C(x,7)-25,g,end),
           (lambda x,_:7*x*(C(x,7)-25)-B(x),g,end)]
    nums=[positive(fun,a,b) for fun,a,b in tests]
    assert all(nums)
    return sum(nums)
@lru_cache(None)
def inner_signs():
    def M(r,z,x):
        return 21*r*(r+2*z)*(A(x)+A(r))-B(x)-B(r)+7*z*(C(x,31)-C(-r,31))
    a=positive(lambda r,z:M(r,z,Q(9,5)),2,Q(27,10),0,Q(1,4))
    b=positive(lambda r,z:M(r,z,z),2,Q(27,10),Q(1,4),1)
    assert a and b
    return a+b

def middle_test(w,l,h,S):
    a,b=[i for i,d in enumerate(w) if d=='3'][1:3]
    if not w.index('5')<a<b<w.rindex('5'):return
    z=w.index('6');t=[k for k,d in enumerate(w) if d=='4'][1]
    if not a<t<b:return
    # The first and fourth critical points of the central group.
    i,j=[k for k,d in enumerate(w) if d=='1'][1:5:3]
    if not w.index('5')<i<a<t<b<j<w.rindex('5'):return
    boxes=list(middle(w,l,h,S,a,b))
    def inside(i,u,v):
        return boxes[i] and S*u<=boxes[i][0]<=boxes[i][1]<=S*v
    if not inside(t,-Q(1,10),Q(1,10)):return
    if not (inside(i,-3,-2) and inside(j,1,3)):return
    # L>=2 and the second D5 root exceeds 1. Stronger products below.
    F=lambda k,d:signature(w,k)[d]
    if a<z<t and F(a,0)==F(b,0)==1 and F(z,0)==F(t,2)==-1 and inside(j,2,3):
        return 'left6',1
    if not (F(a,1)==1 and F(b,1)==-1 and F(t,2)==1):return
    if t<z<b and F(z,0)==1 and F(i,0)==-1 and inside(i,-Q(27,10),-2) and inside(j,Q(9,5),3):
        u=[p for p,d in enumerate(w) if d=='2'][3]
        if b<u<j and F(b,2)==1 and F(u,0)==1 and F(u,1)==1:
            return 'inside6',inner_signs()
    if j<z and F(t,0)==-1 and F(j,0)==1 and inside(i,-3,-Q(21,10)) and inside(j,2,Q(12,5)):
        return 'right6',outer_signs()
