"""Exact universal model with P''' roots 0,u,u+(1-u)v,1.

The three integration constants are A=-F1(b)+(F1(b)-F1(a))*Y0, B=-1/8+Y1/4,
C=-1/64+Y2/32. All realizations admit these bounds; see STAGE4_PROOFS.
Full Hermite matrices of P,P',P'' have entries at most quadratic in Y.
"""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
from math import comb,lcm
import json
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
FREE=((1,0,0),(0,1,0),(0,0,1),(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2),(0,0,0))

def signature(w):
    tail=''.join(str(int(c)-3) for c in w if c>='3')
    markers=[i for i,c in enumerate(w) if c=='3']+[w.index('6')]
    return tail,tuple((-1)**w[x+1:].count(str(j)) for x in markers for j in range(3))

def reflected(key):
    tail,z=key
    return tail[::-1],tuple((-1)**(j+1)*z[3*(3-i)+j] for i in range(4) for j in range(3))+tuple((-1)**(j+1)*z[12+j] for j in range(3))

def generate():
    import sympy as s
    x,u,v,Y0,Y1,Y2=s.symbols('x u v Y0 Y1 Y2');ys=(Y0,Y1,Y2)
    a=u;b=u+(1-u)*v;points=(0,a,b,1);mean=(1+a+b)/4
    R=s.expand(x*(x-a)*(x-b)*(x-1));P=R
    for _ in range(3):P=s.integrate(P,x)
    F1=s.integrate(R,x);A=-F1.subs(x,b)+(F1.subs(x,b)-F1.subs(x,a))*Y0
    P=s.expand(P+A*x*x/2+(-s.Rational(1,8)+Y1/4)*x-s.Rational(1,64)+Y2/32)
    entries=[];names=[]
    def append(expr,name):
        expr=s.expand(expr)
        if name[0]!='moment':
            # Remove only explicit strictly positive factors on the open square.
            for factor in (u,1-u,v,1-v,b):
                while True:
                    quotient,remainder=s.div(expr,factor,u,v,*ys)
                    if remainder!=0:break
                    expr=s.expand(quotient)
        poly=s.Poly(expr,u,v,*ys);terms=[]
        for power,c in poly.terms():
            if power[2:] not in FREE:raise ValueError('Unexpected cubic integration-constant term')
            terms.append([list(power),int(s.numer(c)),int(s.denom(c))])
        entries.append(terms);names.append(name)
    for i,t in enumerate(points+(mean,)):
        for j in range(3):append(s.diff(P,x,j).subs(x,t),['marker',i,j])
    # Divided stationary/inflection value comparisons: exact cancellation of
    # integration constants and positive root-gap factors, including boundaries.
    for j in range(3):
        f=s.diff(P,x,j)
        for left in range(4):
            for right in range(left+1,4):
                span=points[right]-points[left];power=3 if j==2 else 1
                q=s.cancel((f.subs(x,points[right])-f.subs(x,points[left]))/span**power)
                append(q,['marker_difference',j,left,right])
    for j in range(1,4):
        for i,t in enumerate(points):append(s.diff(R,x,j).subs(x,t),['tail_root',j,i])
    for j in range(3):append(s.diff(R,x,j).subs(x,mean),['tail_mean',j])
    for i,t in enumerate(points):append(mean-t,['mean_position',i])
    # Strict Laguerre inequalities for all non-linear derivatives at all anchors.
    for j in range(6):
        f=s.diff(P,x,j);m=7-j
        L=s.expand((m-1)*s.diff(f,x)**2-m*f*s.diff(f,x,2))
        for i,t in enumerate(points+(mean,)):append(L.subs(x,t),['laguerre',j,i])
    # Exact tangent, chord and trapezoid remainders on marker intervals.
    anchors=points+(mean,)
    for j in range(5):
        f=s.diff(P,x,j);antiderivative=s.integrate(P,x) if j==0 else s.diff(P,x,j-1)
        for left in range(5):
            for right in range(left+1,5):
                aa=anchors[left];bb=anchors[right];h=bb-aa
                expressions=((f.subs(x,bb)-f.subs(x,aa)-h*s.diff(f,x).subs(x,aa))/h**2,
                  (f.subs(x,aa)-f.subs(x,bb)+h*s.diff(f,x).subs(x,bb))/h**2,
                  (h*(f.subs(x,aa)+f.subs(x,bb))-2*(antiderivative.subs(x,bb)-antiderivative.subs(x,aa)))/h**3)
                for mode,expr in enumerate(expressions):append(s.cancel(expr),['convexity',j,left,right,mode])
    blocks=[]
    for derivative,n in ((0,7),(1,6),(2,5)):
        poly=s.Poly(s.diff(P,x,derivative),x).monic();coeff=poly.all_coeffs();S=[s.Integer(n)]
        for k in range(1,2*n-1):
            if k<=n:value=-sum(coeff[j]*S[k-j] for j in range(1,k))-k*coeff[k]
            else:value=-sum(coeff[j]*S[k-j] for j in range(1,n+1))
            S.append(s.expand(value))
        start=len(entries)
        for k,value in enumerate(S):append(value,['moment',n,k])
        blocks.append([n,start])
    for i,expr in enumerate((u,1-u,v,1-v)):append(expr,['domain',i])
    # S2(P)<=V(P)+7*(3/4)^2 <= 7/2+63/16=119/16.
    # Elementary symmetric sums: |e_k|<=binom(7,k)*(S2/k)^(k/2).
    assert F(1,25)*F(119,80)**5<1
    assert F(1,30)*F(119,96)**3<F(1,8)
    assert F(1,210**2)*F(119,112)**7<F(1,64**2)
    # P''(0)=A>0, P''(1)<0, and integral_0^1 R>=-1/20 imply A<1/20.
    return {'entries':entries,'names':names,'blocks':blocks,'free_monomials':[list(e) for e in FREE],
            'normalization':'A=-F1(b)+(F1(b)-F1(a))*Y0; P triple integral of x(x-u)(x-u-(1-u)v)(x-1), plus A*x^2/2+B*x+C'}

def check_model():
    saved=json.loads((ROOT/'data/quartic_boundary_model.json').read_text());fresh=generate()
    if saved!=fresh:raise ValueError('Stored quartic-anchor equations differ from exact symbolic derivation')
    return {'forms':len(fresh['entries']),'hermite_orders':[n for n,start in fresh['blocks']],'exact_model':True}

@lru_cache(None)
def model():
    path=ROOT/'data/quartic_boundary_model.json'
    if not path.exists():path.write_text(json.dumps(generate(),separators=(',',':'))+'\n')
    data=json.loads(path.read_text());entries=data['entries'];D=max(max(power[:2]) for form in entries for power,num,den in form)
    den=lcm(*(den for form in entries for power,num,den in form));den*=lcm(*(comb(D,i) for i in range(D+1)))**2
    array=np.zeros((len(entries),10,D+1,D+1),dtype=object);index={e:i for i,e in enumerate(FREE)}
    for z,terms in enumerate(entries):
        for power,num,divisor in terms:
            p,q=power[:2];k=index[tuple(power[2:])];c=F(num*den,divisor*comb(D,p)*comb(D,q))
            if c.denominator!=1:raise ValueError('Bernstein common denominator')
            c=c.numerator
            for i in range(p,D+1):
                for j in range(q,D+1):array[z,k,i,j]+=c*comb(i,p)*comb(j,q)
    return data,array,den,D

def split(array,axis,D):
    # Common denominator multiplies by 2^D; all coefficients stay integers.
    a=np.moveaxis(array,-2+axis,-1);left=np.empty_like(a);right=np.empty_like(a)
    for j in range(D+1):
        left[...,j]=sum((comb(j,k)*(1<<(D-j)))*a[...,k] for k in range(j+1))
        right[...,j]=sum((comb(D-j,k)*(1<<j))*a[...,j+k] for k in range(D-j+1))
    return np.moveaxis(left,-1,-2+axis),np.moveaxis(right,-1,-2+axis)

def signs(key):
    tail,z=key;data,*_=model();pos=[[i for i,c in enumerate(tail) if c==str(j)] for j in range(4)];mu=pos[3][0];result=[]
    for i,name in enumerate(data['names']):
        kind=name[0]
        if kind=='moment':continue
        if kind=='marker':value=z[3*name[1]+name[2]]
        elif kind=='marker_difference':
            j,left,right=name[1:];a=z[3*left+j];b=z[3*right+j]
            if a==b:continue
            value=b
        elif kind=='convexity':
            j,left,right,mode=name[1:];positions=pos[0]+[mu];lo,hi=sorted((positions[left],positions[right]))
            if j==0:
                a=z[3*left+2];b=z[3*right+2]
                if a!=b or any(lo<r<hi for r in pos[0]):continue
                value=a
            else:
                rr=pos[j-1]
                if any(lo<r<hi for r in rr):continue
                value=(-1)**sum(r>lo for r in rr)
        elif kind=='tail_root':j,k=name[1:];value=(-1)**sum(x>pos[0][k] for x in pos[j])
        elif kind=='tail_mean':value=(-1)**sum(x>mu for x in pos[name[1]])
        elif kind=='mean_position':value=1 if mu>pos[0][name[1]] else -1
        else:value=1
        result.append((i,value))
    return result

if __name__=='__main__':
    data,array,den,D=model();print({'forms':len(data['entries']),'tensor_shape':array.shape,'shape_degree':D,'denominator_bits':den.bit_length()},flush=True)
    print(check_model(),flush=True)
