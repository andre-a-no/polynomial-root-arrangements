"""Reconstruct the inequalities directly in gap coordinates for --cross."""
from itertools import combinations

def check_rows(w,l,h,S,m,expected):
    it=iter(expected)
    def accept(row):
        assert row==next(it)
    def add(v,i,j,c):
        for k in range(min(i,j),max(i,j)):v[k]+=c
    def bounds(y,b,x):
        if b==x:return S,S
        i,j,k=sorted([y,b,x])
        q=784*i+28*j+k
        ends=[]
        for t in (l[q],h[q]):
            pos={i:0,j:t,k:S}
            den=abs(pos[x]-pos[y])
            if not den:return None
            num=S*abs(pos[b]-pos[y])
            ends.append((num//den,-(-num//den)))
        return min(a for a,b in ends),max(b for a,b in ends)
    r=[[i for i in range(28) if w[i]==str(d)] for d in range(7)]
    for d in reversed(range(6)):
        v=[0]*27
        for x in r[d]:add(v,r[6][0],x,1 if x>r[6][0] else -1)
        accept(v);accept([-x for x in v])
    for d in reversed(range(6)):
        for y in range(min(r[d]),max(r[d])+1):
            own=int(w[y])==d
            terms={x: (2 if own else 1)*(1 if y>x else -1) for x in r[d] if x!=y}
            if own:
                for x in r[d+1]:terms[x]=1 if x>y else -1
            if len(set(t>0 for t in terms.values()))==1:continue
            if int(w[y]) in (d,d+1):signs=[1,-1]
            else:
                # The quotient changes sign at each root of either polynomial.
                sig=-1
                for x in range(y):
                    if int(w[x]) in (d,d+1):sig=-sig
                signs=[sig]
            for side in (-1,1):
                cand=[x for x in terms if (x-y)*side>0]
                if not cand:continue
                b=min(cand,key=lambda x:abs(x-y))
                iv={x:bounds(y,b,x) for x in terms}
                if None in iv.values():continue
                for sign in signs:
                    v=[0]*27
                    for x,coef in terms.items():
                        t=coef*sign;u,z=iv[x]
                        if t<0:u=z=(u+z)//2
                        add(v,b,y,t*S*(u+z))
                        add(v,x,y,-t*u*z)
                    accept(v)
    if m:
        for i,j,k in sorted([(0,j,27) for j in range(1,27)]+[(i,i+1,i+2) for i in range(26)]):
            q=784*i+28*j+k
            for sign,t in [(1,l[q]),(-1,h[q])]:
                if (sign==1 and not t) or (sign==-1 and t==S):continue
                v=[0]*27
                add(v,i,j,sign*S);add(v,i,k,-sign*t)
                accept(v)
    assert next(it,None) is None
