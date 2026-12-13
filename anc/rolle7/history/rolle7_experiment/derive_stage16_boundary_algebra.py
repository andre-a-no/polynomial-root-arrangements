"""Verified coefficient identities for the localized boundary; no exclusion."""
from pathlib import Path
import json
import sympy as s
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/stage16'
def main():
 t,a,b,c,d=s.symbols('t a b c d');R=t**4+a*t**3+b*t**2+c*t+d;Q=s.expand((t*t-1)*R);H=s.integrate(Q,t);m=-a/6
 T=10*a*t**3+(18*b+12)*t**2+(6*a+24*c)*t+2*b+28*d
 assert s.expand(s.diff(Q,t,2)-30*R+T)==0
 gap=s.factor(H.subs(t,-1)-H.subs(t,1));assert s.expand(gap-s.Rational(4,15)*(b+5*d+s.Rational(3,7)))==0
 assert s.expand(s.diff(Q,t,5)-120*(6*t+a))==0
 values={a:0,b:-s.Rational(2,3),c:0,d:s.Rational(1,21)};R0=s.factor(R.subs(values));Q0=s.factor(Q.subs(values));P0=t*(t*t-1)**2*(3*t*t-1)
 assert s.expand(21*Q0-s.diff(P0,t))==0 and s.expand(T.subs(values))==0
 assert s.degree(s.gcd(s.Poly(Q0,t),s.Poly(s.diff(Q0,t,2),t)))==4
 assert s.degree(s.gcd(s.Poly(P0,t),s.Poly(s.diff(P0,t,4),t)))==3
 result={'parameterization':'Q=(t^2-1)*(t^4+a*t^3+b*t^2+c*t+d)',
  'boundary_parameters':{str(k):str(v) for k,v in values.items()},'mean_root':str(m),
  'critical_height_gap':str(gap),'necessary_height_condition':'b+5*d+3/7>0',
  'residual_identity':'Q_second_derivative - 30*R = -T','residual_cubic_T':str(T),
  'mean_height_minus_right_height':str(s.factor(H.subs(t,m)-H.subs(t,1))),
  'left_height_minus_mean_height':str(s.factor(H.subs(t,-1)-H.subs(t,m))),
  'boundary_R':str(R0),'common_roots_Q_Q_second':4,'common_roots_P_P_fourth':3,
  'scope':'Exact symbolic identities and a necessary height condition only; no nearby signed-tail class is excluded.'}
 (OUT/'boundary_algebra.json').write_text(json.dumps(result,indent=2)+'\n');print('Verified factorization, two polynomial identities, mean root and common-root degrees')
if __name__=='__main__':main()
