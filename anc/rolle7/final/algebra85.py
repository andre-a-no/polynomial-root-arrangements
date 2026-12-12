"""Polynomial identity checks by interpolation, entirely over Z."""
from itertools import product
from math import comb

def identities():
    # The degree in each of a,b,c is at most 10 (total degree <=10).
    # All tests use 11 distinct integers per coordinate, without division.
    count=0
    for a,b,c in product(range(-5,6),repeat=3):
        t=-a*b;s=a+b;r=s*s;v=c*c
        X=10-r-2*t-v;Y=t+20+r-9*v
        U=-6*r*r-38*r*t+49*r-46*t*t+238*t
        V=(105-35*v)*(r+5*t)
        p4=105*c-35*c**3
        p3=70*(r+t)-7*(r*r+3*r*t+t*t)-2*p4*s
        p2=21*s*t*(10-r-2*t)-6*t*p4
        # The constant term cancels upon subtraction and p1 drops out.
        P=(11,-13,p2,p3,p4,-21,0,1)
        def value(d,x):
            return sum(comb(k,d)*P[k]*x**(k-d) for k in range(d,8))
        assert value(4,c)==0
        assert value(2,a)==value(2,b)==0
        assert value(2,c)==21*(t+c*s-v)*(s*X-c*Y)
        assert b*value(0,a)-a*value(0,b)==(b-a)*(P[0]+t*(s*U-c*V))
        count+=1
    return count
if __name__=='__main__':print(identities())
