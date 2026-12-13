"""Check rounding of every LP row and preservation of rational septics by the coupled contractor."""
from base63 import *
from control62 import known_words
from control63 import support_subset,check_ranges
import bridge63,cone63,slice63
import root57,marked57
from support50 import full_rows
from math import floor,ceil,comb
from fractions import Fraction as F
def run(count=8):
    old_rows,old_matrix=cone63.chartrows,marked57.matrix;cone63.chartrows=support_subset;marked57.matrix=full_rows;marked57.begin.cache_clear()
    nr=intervals=oriented=0
    try:
        for w,pts in known_words(count):
            oriented+=1;v=[F(1)]
            for c,(a,b) in zip(w,pts):
                if c!='0':continue
                x=((a+b)/2).limit_denominator(100000)
                assert a<=x<=b
                v=[p-q*x for p,q in zip([0]+v,v+[0])]
            z=[v[7-j]/(comb(7,j)*root57.B[j-3]) for j in range(3,8)]
            allpts=pts+[(t,t) for t in z];q=512;pad=21
            l=[floor(x*q)-pad for x,X in allpts];h=[ceil(X*q)+pad for x,X in allpts]
            with slice63.enhanced():
                rows=slice63.model(w,l,h,q,True).rows;weights=[6-int(c) for c in w]+[1]*5
                for a in rows:
                    d=1<<max(0,max(abs(int(v)) for v in a).bit_length()-34)
                    rounded=slice63.reduced(w,[a]);rr=[(int(i)+d//2)//d for i in a[:-1]]
                    if not rounded:continue
                    slack=sum(m*abs(d*x-v) for m,x,v in zip(weights,rr,a))
                    C=-((-int(a[-1])-slack)//d);assert rounded==[root57.norm(rr+[C])]
                    assert d*C-a[-1]-sum(m*abs(d*x-v)for m,x,v in zip(weights,rr,a))>=0;nr+=1
                raw=slice63.render(w,l,h)
            with bridge63.enhanced():out=cone63.native(w,raw,'bounds')
            assert out is not None;intervals+=check_ranges(pts,out)
    finally:cone63.chartrows=old_rows;marked57.matrix=old_matrix;marked57.begin.cache_clear()
    return dict(rational_septics=count,orientations=oriented,rounded_rows=nr,verified_ratio_intervals=intervals,false_exclusions=0)
if __name__=='__main__':print(json.dumps(run()),flush=True)
