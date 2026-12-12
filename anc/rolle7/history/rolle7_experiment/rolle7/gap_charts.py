"""Exact ternary covers of a positive root-gap cone, including equality faces.

A split at x_j=c*x_i has three disjoint branches. Their substitutions are
bijective from positive orthants of dimensions n,n-1,n, respectively. A
partial tree excludes nothing. Leaves contain independently checked strict
positive polynomial identities.
"""
from fractions import Fraction as F
from functools import lru_cache
from . import primitive as p,polynomial_cone as pc

def encoded(poly):return tuple(sorted(poly.items()))

@lru_cache(maxsize=20000)
def substitute_one(poly,nv,i,j,ratio,branch):
    c=F(*ratio)
    if c<=0 or not 0<=i<j<nv or branch not in('above','equal','below'):
        raise ValueError('Bad positive-gap split')
    out_nv=nv-1 if branch=='equal' else nv
    one={(0,)*out_nv:F(1)}
    variables=[{tuple(int(k==l) for k in range(out_nv)):F(1)} for l in range(out_nv)]
    if branch=='equal':
        images=[variables[k if k<j else k-1] for k in range(nv) if k!=j]
        images.insert(j,p.scale(variables[i],c))
    else:
        images=list(variables)
        if branch=='above':images[j]=p.add(p.scale(variables[i],c),variables[j])
        else:images[i]=p.scale(p.add(variables[j],variables[i]),1/c)
    powers=[[one] for _ in range(nv)]
    for k in range(nv):
        for _ in range(max((m[k] for m,v in poly),default=0)):
            powers[k].append(p.mul(powers[k][-1],images[k]))
    result={}
    for mon,coeff in poly:
        term={(0,)*out_nv:coeff}
        for k,e in enumerate(mon):term=p.mul(term,powers[k][e])
        result=p.add(result,term)
    return p.primitive(result)

def substitute(B,nv,i,j,ratio,branch):
    return [dict(substitute_one(encoded(poly),nv,i,j,tuple(ratio),branch)) for poly in B]

def verify_node(B,nv,node):
    if set(node)=={'identity'}:
        pc.verify([],B,nv,node['identity']);return 1
    if set(node)!={'i','j','ratio','above','equal','below'}:
        raise ValueError('Incomplete or malformed ternary cover')
    i,j,c=node['i'],node['j'],node['ratio']
    if type(i)is not int or type(j)is not int or len(c)!=2 or any(type(x)is not int or x<=0 for x in c):
        raise ValueError('Invalid chart parameters')
    leaves=0
    for branch in('above','equal','below'):
        transformed=substitute(B,nv,i,j,c,branch)
        leaves+=verify_node(transformed,nv-1 if branch=='equal' else nv,node[branch])
    return leaves

def verify(key,certificate):
    return verify_node(p.constraints(*key),5,certificate)

def search(key,degree=6,seconds=1,max_depth=1):
    stats={'nodes':0,'numerical_failures':0,'unclosed_leaves':0}
    # Mirrored outside gaps first, then an inside/outside comparison.
    pairs=((0,4),(1,3),(0,2))
    def descend(B,nv,depth):
        stats['nodes']+=1
        cert,status=pc.solve([],B,nv,degree,seconds)
        if status not in(0,2):stats['numerical_failures']+=1
        if cert:return {'identity':cert}
        if depth==max_depth:
            stats['unclosed_leaves']+=1;return None
        ii,jj=pairs[min(depth,len(pairs)-1)];i=min(ii,nv-2);j=min(jj,nv-1)
        node={'i':i,'j':j,'ratio':[1,1]}
        # Check the equality face explicitly. Failure of any child stops the
        # tree; the already closed children are not counted as an exclusion.
        for branch in('equal','above','below'):
            child=descend(substitute(B,nv,i,j,(1,1),branch),nv-1 if branch=='equal' else nv,depth+1)
            if child is None:return None
            node[branch]=child
        return node
    tree=descend(p.constraints(*key),5,0)
    if tree:stats['verified_leaves']=verify(key,tree)
    return tree,stats
