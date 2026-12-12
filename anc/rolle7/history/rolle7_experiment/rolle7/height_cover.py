"""Exact four-parameter covers for the complete primitive interval.

The cover uses rational endpoint root isolation and monotonicity of ordered
derivative roots in the roots of Q. Missing branches never exclude a word.
"""
from fractions import Fraction as F
from functools import lru_cache
import time
from .words import derivative_word
from .full_height import signs

WEIGHTS=(41,216,27,272,27,216,41)
assert all(sum(F(w,840)*F(k,6)**d for k,w in enumerate(WEIGHTS))==F(1,d+1) for d in range(8))

def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def minus(a,b):return (a[0]-b[1],a[1]-b[0])
def scale(a,c):return(a[0]*c,a[1]*c) if c>=0 else(a[1]*c,a[0]*c)
def multiply(a,b):
    p=[x*y for x in a for y in b];return min(p),max(p)

def ordered_box(box):
    lo=(F(-1),)+tuple(a for a,b in box)+(F(1),);hi=(F(-1),)+tuple(b for a,b in box)+(F(1),)
    if any(lo[i]>=hi[j] for i in range(6) for j in range(i+1,6)):return None
    lo=tuple(max(lo[:i+1]) for i in range(6));hi=tuple(min(hi[i:]) for i in range(6))
    return tuple(zip(lo,hi))

@lru_cache(maxsize=8192)
def endpoint_roots(roots):
    import sympy as s
    from .witnesses import from_integer_roots
    x=s.Symbol('x');coeff=from_integer_roots(roots);Q=s.Poly.from_list([s.Rational(c.numerator,c.denominator) for c in coeff],x)
    result=[(r,r) for r in roots]
    for j in range(1,6):
        intervals=Q.diff((x,j)).intervals(eps=s.Rational(1,2**20));current=[]
        for (a,b),multiplicity in intervals:current.extend([(F(a),F(b))]*multiplicity)
        if len(current)!=6-j:raise ValueError('Endpoint isolation lost real roots')
        result.extend(current)
    return tuple(result)

@lru_cache(maxsize=4096)
def bounds(box):
    R=ordered_box(box)
    if R is None:return None
    low=endpoint_roots(tuple(a for a,b in R));high=endpoint_roots(tuple(b for a,b in R))
    return R,tuple((a[0],b[1]) for a,b in zip(low,high))

def marker_order(word):
    offsets=(0,6,11,15,18,20);counts=[0]*6;order=[]
    for c in derivative_word(word):
        j=int(c);order.append(offsets[j]+counts[j]);counts[j]+=1
    return order

def average_bound(R,t,u):
    total=(F(0),F(0))
    for k,w in enumerate(WEIGHTS):
        node=plus(scale(t,F(6-k,6)),scale(u,F(k,6)));q=(F(1),F(1))
        for r in R:q=multiply(q,minus(node,r))
        total=plus(total,scale(q,F(w,840)))
    return total

def reason(word,box):
    data=bounds(box)
    if data is None:return {'kind':'root_order'}
    R,nodes=data;order=marker_order(word);T=[nodes[i] for i in order];z=signs(word)
    for i in range(20):
        if T[i][0]>=T[i+1][1]:return {'kind':'tail_order','index':i}
    for distance in range(1,21):
        for i in range(21-distance):
            j=i+distance
            if z[i]==z[j]:continue
            b=scale(average_bound(R,T[i],T[j]),int(z[j]))
            if b[1]<=0:return {'kind':'height','left':i,'right':j}
    return None

def verify_leaf(word,box,leaf):
    data=bounds(box)
    if leaf=={'kind':'root_order'}:
        if data is not None:raise ValueError('False root-order leaf')
        return
    if data is None:raise ValueError('Unexpected leaf on empty root domain')
    R,nodes=data;T=[nodes[i] for i in marker_order(word)]
    if set(leaf)=={'kind','index'} and leaf['kind']=='tail_order':
        i=leaf['index']
        if type(i)is not int or not 0<=i<20 or T[i][0]<T[i+1][1]:raise ValueError('False tail-order leaf')
    elif set(leaf)=={'kind','left','right'} and leaf['kind']=='height':
        i,j=leaf['left'],leaf['right'];z=signs(word)
        if type(i)is not int or type(j)is not int or not 0<=i<j<21 or z[i]==z[j]:raise ValueError('Invalid height pair')
        if scale(average_bound(R,T[i],T[j]),int(z[j]))[1]>0:raise ValueError('False height bound')
    else:raise ValueError('Invalid leaf')

def split(box,axis):
    a,b=box[axis];mid=(a+b)/2;left=list(box);right=list(box);left[axis]=(a,mid);right[axis]=(mid,b)
    return tuple(left),tuple(right)

def verify_tree(word,tree):
    def walk(box,node):
        if set(node)=={'leaf'}:verify_leaf(word,box,node['leaf']);return 1
        if set(node)!={'axis','left','right'} or type(node['axis'])is not int or not 0<=node['axis']<4:raise ValueError('Incomplete four-parameter cover')
        a,b=split(box,node['axis']);return walk(a,node['left'])+walk(b,node['right'])
    return walk(((F(-1),F(1)),)*4,tree)

def search(word,depth=16,nodes=256,seconds=10):
    started=time.monotonic();stats={'nodes':0,'closed_leaves':0,'depth':0}
    def visit(box,d):
        if stats['nodes']>=nodes or time.monotonic()-started>=seconds:return None
        stats['nodes']+=1;stats['depth']=max(stats['depth'],d);leaf=reason(word,box)
        if leaf is not None:stats['closed_leaves']+=1;return {'leaf':leaf}
        if d==depth:return None
        axis=max(range(4),key=lambda i:(box[i][1]-box[i][0],-i));a,b=split(box,axis);left=visit(a,d+1)
        if left is None:return None
        right=visit(b,d+1)
        if right is None:return None
        return {'axis':axis,'left':left,'right':right}
    tree=visit(((F(-1),F(1)),)*4,0);stats['seconds']=time.monotonic()-started
    if tree:stats['verified_leaves']=verify_tree(word,tree)
    return tree,stats
