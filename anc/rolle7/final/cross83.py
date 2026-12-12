"""Reconstruct local and two-distance inequalities directly in gap coordinates."""
from fractions import Fraction

def validate(key,v,l,h,S,A,B,sg,value):
    i,j,k=key
    inside=Fraction(value,S)
    outside=0
    if i>A and (c:=max(v[:i-A]))>0:
        t=Fraction(h[784*A+28*i+k],S)
        outside+=c*t/(1-t)
    if k<B and (c:=max(v[k-A:]))>0:
        t=Fraction(l[784*i+28*k+B],S)
        outside+=c*(1-t)/t
    f=max(v[i-A:j-A])
    g=max(v[j-A:k-A])
    assert (f-g)*sg>0 and outside+inside*f+(1-inside)*g<=0

def check_rows(w,l,h,S,A,B,wide,mixed,expected):
    it=iter(expected)
    def accept(row):
        assert row[:A]==[0]*A and row[B:]==[0]*(27-B)
        assert row[A:B]==next(it)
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
    if A==0 and B==27:
        for d in reversed(range(6)):
            v=[0]*27
            for x in r[d]:add(v,r[6][0],x,1 if x>r[6][0] else -1)
            accept(v);accept([-x for x in v])
    delayed=[]
    for d in reversed(range(6)):
        for y in range(max(A,min(r[d])),min(B,max(r[d]))+1):
            own=int(w[y])==d
            terms={x: (2 if own else 1)*(1 if y>x else -1) for x in r[d] if x!=y}
            if own:
                for x in r[d+1]:terms[x]=1 if x>y else -1
            if len(set(t>0 for t in terms.values()))==1:continue
            if int(w[y]) in (d,d+1):signs=[1,-1]
            else:
                sig=-1
                for x in range(y):
                    if int(w[x]) in (d,d+1):sig=-sig
                signs=[sig]
            pairs=[]
            for side in (-1,1):
                cand=[x for x in terms if A<=x<=B and (x-y)*side>0]
                if not cand:continue
                b=min(cand,key=lambda x:abs(x-y))
                iv={x:bounds(y,b,x) for x in terms}
                if None in iv.values():continue
                pairs.append((b,iv))
                for sign in signs:
                    v=[0]*27
                    for x,coef in terms.items():
                        t=coef*sign;u,z=iv[x]
                        if x<A or x>B:
                            add(v,b,y,t*S*(z if t>0 else u))
                        else:
                            if t<0:u=z=(u+z)//2
                            add(v,b,y,t*S*(u+z))
                            add(v,x,y,-t*u*z)
                    accept(v)
            if not mixed or len(pairs)!=2:continue
            (b,left),(g,right)=pairs
            for sign in signs:
                for rule in range(4):
                    v=[0]*27
                    for x,coef in terms.items():
                        t=coef*sign
                        first=[0,1,int(x>y),int(x<y)][rule]
                        if x<A or x>B:
                            pivot,iv=pairs[first]
                            add(v,pairs[1-first][0],y,t*S*iv[x][int(t>0)])
                        else:
                            second=1-first if t>0 else first
                            alpha=left[x][first];beta=right[x][second]
                            add(v,y,b,t*S*beta);add(v,y,g,t*S*alpha)
                            add(v,y,x,-t*alpha*beta)
                    delayed.append(v)
    assert not wide
    for i,j,k in sorted([(A,j,B) for j in range(A+1,B)]+[(i,i+1,i+2) for i in range(A,B-1)]):
        q=784*i+28*j+k
        for sign,t in [(1,l[q]),(-1,h[q])]:
            if (sign==1 and not t) or (sign==-1 and t==S):continue
            v=[0]*27
            add(v,i,j,sign*S);add(v,i,k,-sign*t)
            accept(v)
    for v in delayed:accept(v)
    assert next(it,None) is None
