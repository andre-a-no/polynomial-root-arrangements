from base50 import *
def shape(w):
    fixed=[j for j,c in enumerate(w) if int(c)>=2]
    t=''.join(str(int(w[j])-2) for j in fixed)
    p=sum((w[j:].count('0')%2==0)<<k for k,j in enumerate(fixed))
    q=sum((w[j:].count('1')%2==0)<<k for k,j in enumerate(fixed))
    return t,q,p
def both(w):
    a,b=shape(w),shape(w[::-1])
    return (*min(a,b),int(b<a))
if __name__=='__main__':
    with (P/'shape.plan').open('w')as f:
        for w in base():print(w,*both(w),file=f)
