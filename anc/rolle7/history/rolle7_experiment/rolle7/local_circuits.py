"""Exact local positive-circuit obstructions at the stage16 limiting sextic.

No floating point arithmetic is used to verify a circuit. Rows are exact
coefficient identities F_i(q)=A_i(q,r) q. Signed 4x4 minors of five rows
produce an identically zero combination. Strictly same-sign minors make
F_i>0 impossible throughout the specified rational root box.
"""
from fractions import Fraction as F
from itertools import permutations
from functools import lru_cache
import sympy as s

def iv(x):
 return x if isinstance(x,tuple) else (F(x),F(x))
def add(x,y):
 x,y=iv(x),iv(y);return x[0]+y[0],x[1]+y[1]
def neg(x):
 x=iv(x);return -x[1],-x[0]
def mul(x,y):
 x,y=iv(x),iv(y);p=[a*b for a in x for b in y];return min(p),max(p)
def power(x,n):
 x=iv(x)
 if n==0:return iv(1)
 if n%2:return x[0]**n,x[1]**n
 return (0 if x[0]<=0<=x[1] else min(x[0]**n,x[1]**n),max(x[0]**n,x[1]**n))
def total(xs):
 out=iv(0)
 for x in xs:out=add(out,x)
 return out
def determinant(M):
 n=len(M);ans=iv(0)
 for p in permutations(range(n)):
  term=iv((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
  for i,j in enumerate(p):term=mul(term,M[i][j])
  ans=add(ans,term)
 return ans
def evaluate(terms,box):
 ans=iv(0)
 for mon,c in terms:
  term=iv(c)
  for x,k in zip(box,mon):term=mul(term,power(x,k))
  ans=add(ans,term)
 return ans

@lru_cache(maxsize=1)
def symbolic_rows():
 t=s.Symbol('t');a,B,c,D=s.symbols('a B c D');q=(a,B,c,D)
 R=t**4+a*t**3+(B-s.Rational(2,3))*t*t+c*t+D+s.Rational(1,21)
 Q=(t*t-1)*R;H=s.integrate(Q,t);m=-a/6
 T=10*a*t**3+18*B*t*t+(6*a+24*c)*t+2*B+28*D
 assert s.expand(s.diff(Q,t,2)-30*R+T)==0
 expr=[H.subs(t,-1)-H.subs(t,1),H.subs(t,-1)-H.subs(t,m),H.subs(t,m)-H.subs(t,1),s.diff(Q,t).subs(t,m),s.diff(Q,t,3).subs(t,m)]
 rows=[]
 for z in expr:
  z=s.Poly(s.expand(z),*q);out=[s.S(0)]*4
  for mon,coef in z.terms():
   assert any(mon),'Each expression must vanish at q=0'
   j=next(j for j,e in enumerate(mon) if e);exponents=list(mon);exponents[j]-=1
   out[j]+=coef*s.prod(x**e for x,e in zip(q,exponents))
  assert s.expand(sum(x*v for x,v in zip(q,out))-z.as_expr())==0
  rows.append(tuple(tuple((mon,F(coef)) for mon,coef in s.Poly(z,*q).terms()) for z in out))
 return tuple(rows)

def signs(tail):
 counts=[0]*6;pos={}
 for k,ch in enumerate(tail):
  j=int(ch);pos[j,counts[j]]=k;counts[j]+=1
 assert counts==[6,5,4,3,2,1]
 def at(order,marker):return (-1)**sum(pos[order,j]>pos[marker] for j in range(6-order))
 return [at(2,(0,i)) for i in range(1,5)]+[1,1,at(1,(5,0)),at(3,(5,0))]

def coefficient_box(roots):
 coeff=[iv(1)]
 for r in roots:
  out=[iv(0)]*(len(coeff)+1)
  for j,v in enumerate(coeff):out[j]=add(out[j],v);out[j+1]=add(out[j+1],neg(mul(r,v)))
  coeff=out
 return (coeff[1],add(coeff[2],F(2,3)),coeff[3],add(coeff[4],-F(1,21)))

def matrix(tail,mean_sign,roots):
 assert mean_sign in (-1,1) and len(roots)==4
 assert all(a<=b for a,b in roots)
 q=coefficient_box(roots);rows=[]
 for r in roots:
  rows.append([neg(add(mul(10,power(r,3)),mul(6,r))),neg(add(mul(18,power(r,2)),2)),neg(mul(24,r)),iv(-28)])
 expr=symbolic_rows()
 for j in (0,1 if mean_sign==-1 else 2,3,4):rows.append([evaluate(v,q) for v in expr[j]])
 return [[mul(v,sg) for v in row] for row,sg in zip(rows,signs(tail))]

def check(tail,mean_sign,roots,indices):
 assert len(indices)==len(set(indices))==5 and all(type(i)is int and 0<=i<8 for i in indices)
 A=matrix(tail,mean_sign,roots);M=[A[i] for i in indices]
 minors=[mul((-1)**i,determinant(M[:i]+M[i+1:])) for i in range(5)]
 assert all(v[0]>0 for v in minors) or all(v[1]<0 for v in minors), 'Circuit not certified'
 return minors
