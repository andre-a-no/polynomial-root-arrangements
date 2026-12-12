"""Exact correlated height comparisons by the Bernstein product on [a,b].

Q has six real roots. The sign of integral_a^b Q is the sign of its
average on that interval, because the tail requires a<b. This removes the
small positive interval length and avoids subtraction of two primitives.
All returned nonpositive scores are rigorous upper bounds or contradictions.
Positive centered scores may terminate before the nonnegative radius sum.
"""
from functools import lru_cache
from math import comb
from . import ordered_root_boxes as roots

def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def mul(x,y):
 v=(x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]);return min(v),max(v)
def scale(x,c):return (c*x[0],c*x[1]) if c>=0 else (c*x[1],c*x[0])

def sums(left,right):
 """Coefficients of prod(left_i + right_i*z), enclosed over intervals."""
 coeff=[(1,1)]
 for a,b in zip(left,right):
  out=[(0,0)]*(len(coeff)+1)
  for k,v in enumerate(coeff):out[k]=add(out[k],mul(v,a));out[k+1]=add(out[k+1],mul(v,b))
  coeff=out
 return coeff

def average(left,right,weight=None):
 """420 times integral_0^1 weight(u)*prod((1-u)left_i+u right_i) du."""
 degree=len(left);out=(0,0)
 for k,v in enumerate(sums(left,right)):
  numerator=420;denominator=(degree+1)*comb(degree,k)
  if weight is not None:
   denominator*=degree+2;numerator*=degree-k+1 if weight=='left' else k+1
  assert numerator%denominator==0
  out=add(out,scale(v,numerator//denominator))
 return out

@lru_cache(maxsize=131072)
def geometry(box,N):
 lo,hi=box;l=(0,)+lo+(N,);u=(0,)+hi+(N,)
 lower=roots.root_bounds(l);upper=roots.root_bounds(u)
 markers=tuple((a[0],b[1]) for a,b in zip(lower,upper))
 return l,u,markers

def differences(marker,l,u):return tuple((marker[0]-b,marker[1]-a) for a,b in zip(l,u))

def endpoint_jacobian_times6(marker,j):
 if marker<6:return (6,6) if marker==j else (0,0)
 if marker==20:return (1,1)
 return (0,6)

def bound(tail,p,n,box,N,centered=False):
 order=roots.order_indices(tail);left,right=sorted((p,n));li,ri=order[left],order[right];sgn=1 if p>n else -1
 l,u,markers=geometry(box,N);a,b=markers[li],markers[ri];da,db=differences(a,l,u),differences(b,l,u)
 if not centered:return scale(average(da,db),sgn)[1]
 center=tuple(x+y for x,y in zip(l,u));cm=roots.root_bounds(center);ca,cb=differences(cm[li],center,center),differences(cm[ri],center,center)
 total=6*scale(average(ca,cb),sgn)[1]
 if total>0:return total
 partial=[];A=B=(0,0)
 for j in range(6):
  xa=da[:j]+da[j+1:];xb=db[:j]+db[j+1:]
  v=average(xa,xb);partial.append(v);A=add(A,average(xa,xb,'left'));B=add(B,average(xa,xb,'right'))
 for j in range(1,5):
  gradient=add(scale(partial[j],-6),add(mul(A,endpoint_jacobian_times6(li,j)),mul(B,endpoint_jacobian_times6(ri,j))))
  total+=32*(u[j]-l[j])*max(abs(v) for v in gradient)
 return total
