from cone55 import times,plus,scale
import math
def polynomial(base,geom):
    n=7-base;dim=n-1+len(geom)-1;one={(0,)*dim:1}
    units=[{tuple(int(i==j) for j in range(dim)):1} for i in range(dim)]
    marks=[scale(plus(*units[:i]),n) for i in range(dim+1)]
    X=[marks[i] for i in geom[0]];marks.append(plus(*(plus(*units[:i]) for i in geom[0])))
    p=[one]
    for x in X:p=[plus(a,scale(times(b,x),-1)) for a,b in zip([{},*p],[*p,{}])]
    p=[scale(c,5040) for c in p];h0=base-len(geom)+1
    for d in range(base-1,-1,-1):
        c=[{}]+[{e:v//(k+1) for e,v in a.items()} for k,a in enumerate(p)]
        p=c
        if d>=h0:
            anchor=marks[geom[base-d][0]];v={}
            for t in p[::-1]:v=plus(times(v,anchor),t)
            p[0]=scale(v,-1)
    return p,marks,dim
