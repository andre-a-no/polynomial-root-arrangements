"""Independent interpolation and root isolation on strictly realizable arrangements."""
from base56 import *
from model56 import layout,parse,Registry,build,constraints
from trace56 import system,constraints_trace
from cross56 import signs,nominate,inequality
from checkcone55 import basis
from random import Random
from fractions import Fraction as F
import sympy as sp
from math import gcd,lcm,prod,factorial
from collections import Counter
def run():
    x=sp.symbols('x');rng=Random(565557);hist=Counter()
    for sample in range(2):
        roots=sorted(rng.sample(range(900),7));p=sp.Poly(prod(x-z for z in roots),x);target=[]
        for d in range(7):
            intervals=p.intervals(eps=sp.Rational(1,10**18));assert len(intervals)==7-d
            target.append([sp.Rational(round((a+b)*10**7/2),10**7) for (a,b),m in intervals]);p=p.diff()
        for mode in ['2','5_2123','5_41_212','5_312_22','4_213','6_3012_22','6_21234','6_412_223','5_10234','4_1123']:
            b,sel=parse(mode);use=dict(sel);fixed=list(target[b])
            p=sp.Poly(prod(x-r for r in target[b]),x)
            for d in range(b-1,-1,-1):
                p=p.integrate()
                if d in use:
                    nodes=[target[d][i] for i in use[d]];fixed.extend(nodes)
                elif d<min([b,*use]):
                    nodes=[target[d][len(target[d])//2]]
                else:continue
                q=sp.interpolate([(r,p.eval(r)) for r in nodes],x);p=p-sp.Poly(q,x)
            points=[]
            for d in range(7):
                bb=p.intervals(eps=sp.Rational(1,10**18));assert len(bb)==7-d
                points.extend((F(a),F(b),d) for (a,b),m in bb);p=p.diff()
            points.sort();assert all(a[1]<b[0] for a,b in zip(points,points[1:]))
            for rev in (False,True):
                zs=[(-b,-a,d) for a,b,d in reversed(points)] if rev else points;w=''.join(str(d) for a,b,d in zs)
                ss=tuple((d,tuple(sorted(6-d-r for r in rs))) for d,rs in sel) if rev else sel
                g,pos=layout(w,b,ss);coords=sorted(F(-v if rev else v) for v in fixed);gaps=[r-l for l,r in zip(coords,coords[1:])]
                assert all(zs[i][0]<=v<=zs[i][1] for v,i in zip(coords,pos))
                if sample==0 and mode in ('2','5_2123'):
                    from control_moments56 import check as moment_check
                    from model56 import name
                    hist['moment_rows']+=moment_check(w,name(b,ss),zs,coords)
                denominator=lcm(*(v.denominator for v in gaps));gap=[int(v*denominator) for v in gaps];n=len(gap);tables={}
                def value(d,v):
                    if d not in tables:tables[d]=[factorial(d)//prod(factorial(i) for i in e)*prod(z**h for z,h in zip(gap,e)) for e in basis(n,d)[0]]
                    return sum(k*z for k,z in zip(v,tables[d]))
                dim,reg,*_=system(g);allowed=constraints_trace(w,g,pos);assert n==dim
                for idx in allowed:
                    d,v=reg.data[abs(idx)-1]
                    assert value(d,v)*(1 if idx>0 else -1)>0,(mode,w,idx)
                hist['interpolation_and_trace_signs']+=len(allowed);hist['oriented_charts']+=1
                if g[-1][0]!=2:continue
                from algebraic56 import context,system_a,difference
                extra,limits=context(w,g,pos);alg=system_a(g)[1]
                for idx in extra:
                    d,v=alg.data[abs(idx)-1]
                    assert value(d,v)*(1 if idx>0 else -1)>0,(w,mode,idx)
                lower=[i for i,z in enumerate(limits) if z<0];upper=[i for i,z in enumerate(limits) if z>0]
                for z in range(60):
                    aa=rng.choice(lower);bb=rng.choice(upper);dreg=Registry(n);j=dreg.add(difference(g,aa,bb),6)
                    assert j==1 and value(*dreg.data[0])>0,(w,mode,aa,bb)
                hist['quadratic_remainder_signs']+=len(extra)+60
                sg,ori=signs(w,g,pos);lo=[i for i,k in enumerate(sg) if k<0];hi=[i for i,k in enumerate(sg) if k>0]
                tests=set(nominate(g,sg))
                for k in range(70):tests.add((rng.choice(lo),rng.choice(hi)))
                for a,c in tests:
                    d,z=inequality(g,a,c,ori);local=Registry(n);key=local.add(z,d)
                    assert key==1 and value(*local.data[0])>0,(mode,w,a,c)
                hist['cross_interval_signs']+=len(tests)
    print(json.dumps(hist))
if __name__=='__main__':run()
