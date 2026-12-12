"""Withhold 256 known canonical words and search them with the retained polynomial directions."""
from base63 import *
from check59 import tables
from control59 import select
from search59 import search
from build59 import build
import subprocess
from direction63 import shape
def check_signs(c,g):
    import sympy as sp
    x=sp.symbols('x');p=sp.Poly.from_list(list(reversed(c)),x)
    _,_,slabs,on=shape(c,g);checked=0
    for d in range(7):
        def sign(a):return int(sp.sign(a))
        for j in (0,1):assert on[j][d]==(sign(p.eval(j)),)*2
        if p.is_zero:
            assert all(t[d]==(0,0) for t in slabs)
        else:
            q=p.sqf_part()
            for v in (0,1):
                if q.eval(v)==0:q=q.exquo(sp.Poly(x-v,x))
            for z,(a,b,v) in enumerate(((-sp.oo,0,-1),(0,1,sp.Rational(1,2)),(1,sp.oo,2))):
                lo,hi=slabs[z][d]
                if lo!=hi:continue
                assert lo==sign(p.eval(v)) and (q.degree()==0 or q.count_roots(a,b)==0)
                checked+=1
        p=p.diff()
    return checked

def check(waves):
    import base59
    known,base=dataset();xs=select(known,base)
    seen=set()
    for wave in waves:
        for p,c in wave.values():
            if p[0]=='reverse':p=p[1]
            if p[0] in ('jet','two','direction'):seen.add((p[0],tuple(p[1]),p[2]))
    with tempfile.TemporaryDirectory() as td:
        folder=Path(td);data=folder/'data';tab=folder/'directions';tails=folder/'six'
        build(base59.SOURCE,folder/'bin')
        tails.write_text('\n'.join(r['tail'] for r in families())+'\n')
        rows=[];checked=0
        for j,(kind,c,sg) in enumerate(sorted(seen)):
            if kind=='direction':
                checked+=check_signs(c,sg);n,mode,inside,on=shape(c,sg)
            else:n,mode,inside,on=tables(kind,c,sg)
            z=[f'C{j}',n,len(on),{'finite':0,'drop':1,'cluster':2}[mode]]
            for sect in [*inside,*on]:
                for a,b in sect:z.extend(sorted((-sg*a,-sg*b)))
            rows.append(' '.join(map(str,z)))
        tab.write_text('\n'.join(rows)+'\n')
        data.write_text(datafile(known-xs-{w[::-1] for w in xs},base|xs)+'\n'.join(sorted(xs|{w[::-1] for w in xs}))+'\n')
        search(folder/'bin/seek59',tails,data,tab,folder/'check',450,600,60634,4,True)
        assert all(not f.read_bytes() for f in (folder/'check').glob('*.log'))
    return dict(withheld_canonical=len(xs),withheld_oriented=2*len(xs),polynomial_directions=len(seen),sector_signs_checked_by_sturm=checked,false_exclusions=0)

if __name__=='__main__':
    r=ROOT/'results';waves=json.loads((r/'graphs.json').read_text());print(json.dumps(check(waves)),flush=True)
