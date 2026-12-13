"""Exact FLINT accelerator for the portable quadratic identity verifier.

Only the small fixed integer coefficient matrices use NumPy int64; arbitrary
certificate weights and all accumulated identities use FLINT integers.
"""
import numpy as np
from flint import fmpz_mat
from .quadratic import model,ordering
from .words import validate_word
from itertools import combinations_with_replacement
from functools import lru_cache

@lru_cache(None)
def cache(n):
    nodes,V,pairs,E,B=model(n);gp=list(combinations_with_replacement(range(n*(n+1)//2-1),2))
    V=np.array(V,dtype=np.int64);E=np.array(E,dtype=np.int64);B=np.array(B,dtype=np.int64)
    # This guard establishes a conservative bound for all coefficient products.
    m=max(int(np.max(np.abs(V)))*2,int(np.max(np.abs(B))),1)
    if 2*m*m>=2**62:raise ValueError('Fixed coefficient matrix exceeds exact int64 range')
    ii=np.array([i for i,j in pairs]);jj=np.array([j for i,j in pairs])
    return V,E,B,gp,ii,jj,ii==jj

def verify(word,certificate,n=7):
    validate_word(word,n);V,E,B,gp,ii,jj,diag=cache(n);order=ordering(word,n);G=V[order[1:]]-V[order[:-1]];ng=len(G)
    rows=[];weights=[];seen=set();required=set()
    for i,a in certificate['equalities']:
        if type(i)is not int or type(a)is not int or not 0<=i<len(E) or not a or i in seen:raise ValueError('Bad equality')
        seen.add(i);rows.append(E[i].tolist());weights.append(a)
    aa=[];bb=[];seen=set()
    if not certificate['positive']:raise ValueError('Empty positive combination')
    for idx,a in certificate['positive']:
        if type(idx)is not int or type(a)is not int or idx<0 or a<=0 or idx in seen:raise ValueError('Bad positive term')
        seen.add(idx);weights.append(-a)
        if idx<len(gp):
            i,j=gp[idx];aa.append(G[i]);bb.append(G[j]);required.update((i,j))
        else:
            i,j=divmod(idx-len(gp),ng)
            if i>=len(B):raise ValueError('Bad positive index')
            aa.append(B[i]);bb.append(G[j]);required.add(j)
    aa=np.array(aa,dtype=np.int64);bb=np.array(bb,dtype=np.int64)
    P=aa[:,ii]*bb[:,jj]+aa[:,jj]*bb[:,ii];P[:,diag]//=2;rows.extend(P.tolist())
    total=fmpz_mat([weights])*fmpz_mat(rows)
    if any(total[0,i] for i in range(len(ii))):raise ValueError('Quadratic identity failed')
    return sorted((order[k],order[k+1]) for k in required)
