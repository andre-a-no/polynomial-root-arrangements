"""Known realizations, rebuilt from rational chart coordinates and checked by isolation."""
from base55 import *
from checkcone55 import inputs,basis
from mixed55 import layout,cuts
from bern55 import lists,encode
from fractions import Fraction as F
from random import Random
from math import prod,comb,factorial
from itertools import product
import sympy as sp
def run():
    x=sp.symbols('x');rng=Random(5509);count=0;rows=0;forms=0
    for sample in range(4):
        roots=sorted(rng.sample(range(160),7));poly=sp.Poly(prod(x-z for z in roots),x);layers=[]
        for d in range(7):
            intervals=poly.intervals(eps=sp.Rational(1,10**18));assert len(intervals)==7-d
            layers.append([sp.Rational(round((a+b)*10**9/2),10**9) for (a,b),m in intervals]);poly=poly.diff()
        for base in (2,3,4,5):
            leading=sp.Poly(prod(x-z for z in layers[base]),x);anchors=[];labels=[]
            for degree in range(base-1,-1,-1):
                rank=rng.randrange(7-degree);r=layers[degree][rank];ant=leading.integrate();leading=ant-ant.eval(r)
                if degree>=2:anchors.append(r);labels.append(rank)
            z=[];p=leading
            for d in range(7):
                bb=p.intervals(eps=sp.Rational(1,10**15))
                assert len(bb)==7-d
                z.extend((F(a),F(b),d) for (a,b),m in bb);p=p.diff()
            z.sort();assert all(a[1]<b[0] for a,b in zip(z,z[1:]));word=''.join(str(d) for a,b,d in z)
            for rev in (False,True):
                w=word[::-1] if rev else word
                sel=tuple(7-d-1-k if rev else k for d,k in zip(range(base-1,1,-1),labels))
                nodes=sorted((-v if rev else v) for v in layers[base]+anchors)
                # All defining roots are rational in the constructed polynomial.
                _,pos=layout(w,base,sel);zr=[(-b,-a,d) for a,b,d in reversed(z)] if rev else z
                assert all(zr[i][0]<=v<=zr[i][1] for v,i in zip(nodes,pos))
                gaps=[F(b-a) for a,b in zip(nodes,nodes[1:])];den=prod(g.denominator for g in gaps);gaps=[int(g*den) for g in gaps]
                m='m'+str(base)+'_'+''.join(map(str,sel))
                from mixed55 import constraints
                ids=constraints(w,base,sel)
                for mode in [m,'b'+m,'z'+m]:
                    n,get=inputs(w,mode,[],[]);assert n==len(gaps)
                    if mode.startswith('b'):
                        sg,l,u=lists(w,base,sel);ii=sg+[encode(i,j) for i in l for j in u if (i+j)%11==0];forms+=len(ii)-len(sg)
                    elif mode.startswith('z'):ii=constraints(w,base,sel,True)
                    else:ii=ids
                    mult={}
                    for idx in ii:
                        d,v=get(idx)
                        if d not in mult:
                            mult[d]=[factorial(d)//prod(factorial(k) for k in e)*prod(g**k for g,k in zip(gaps,e)) for e in basis(n,d)[0]]
                        assert sum(a*b for a,b in zip(mult[d],v))>0,(w,mode,idx)
                    for a in cuts(w,base,sel,[],[]):assert sum(v*g for v,g in zip(a,gaps))>0
                    rows+=len(ii)
                count+=1
    print(json.dumps({'oriented_charts':count,'necessary_signs':rows,'level_comparisons_included':forms}))
if __name__=='__main__':run()
