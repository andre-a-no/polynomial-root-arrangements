"""Cancel positive span factors at a critical endpoint before bounding.

For a=first root of Q'', b=r2, L=b-a>0:
 integral_a^b Q(t)dt = -L^2 integral_0^1 (1-u) prod_{i!=2}(a+uL-ri)du.
The retained condition is -integral(...)>0. Direct bounds additionally use
the specified marker order. Centered gradients do not assume that the tail
is preserved along the center-to-point segment.
"""
from math import comb,factorial
from .bridge_height import add,mul,scale,sums,geometry,differences,endpoint_jacobian_times6
from .ordered_root_boxes import root_bounds,order_indices

def weighted(left,right,lpower=1,rpower=0):
 degree=len(left);out=(0,0)
 for k,v in enumerate(sums(left,right)):
  numerator=420*factorial(k+rpower)*factorial(degree-k+lpower)
  denominator=factorial(degree+lpower+rpower+1)
  assert numerator%denominator==0
  out=add(out,scale(v,numerator//denominator))
 return out

def shape_data(tail,p,n,box,N,clip):
 order=order_indices(tail);bi,ai=order[p],order[n]
 assert bi==2 and ai==11 and n<p,'This model is the r2 / first Q second derivative pair'
 l,u,markers=geometry(box,N);a,b=markers[ai],markers[bi];da=list(differences(a,l,u));db=list(differences(b,l,u));positions={node:pos for pos,node in enumerate(order)}
 if clip:
  for i in range(6):
   for ds,pos in ((da,n),(db,p)):
    x,y=ds[i]
    if pos==positions[i]:x=y=0
    elif pos>positions[i]:x=max(x,0)
    else:y=min(y,0)
    if x>y:return None
    ds[i]=(x,y)
 return l,u,tuple(da),tuple(db),ai,bi

def bound(tail,p,n,box,N,centered=False):
 d=shape_data(tail,p,n,box,N,not centered)
 if d is None:return -1
 l,u,da,db,ai,bi=d;indices=[i for i in range(6) if i!=2];xa=tuple(da[i] for i in indices);xb=tuple(db[i] for i in indices)
 if not centered:return -weighted(xa,xb)[0]
 center=tuple(x+y for x,y in zip(l,u));cm=root_bounds(center);ca=differences(cm[ai],center,center);cb=differences(cm[bi],center,center)
 total=-6*weighted(tuple(ca[i] for i in indices),tuple(cb[i] for i in indices))[0]
 if total>0:return total
 partial={};A=B=(0,0)
 for k,j in enumerate(indices):
  a0=xa[:k]+xa[k+1:];b0=xb[:k]+xb[k+1:]
  partial[j]=weighted(a0,b0);A=add(A,weighted(a0,b0,2,0));B=add(B,weighted(a0,b0,1,1))
 for j in range(1,5):
  gradient=add(scale(partial.get(j,(0,0)),-6),add(mul(A,endpoint_jacobian_times6(ai,j)),mul(B,endpoint_jacobian_times6(bi,j))))
  total+=16*(u[j]-l[j])*max(abs(v) for v in gradient)
 return total
