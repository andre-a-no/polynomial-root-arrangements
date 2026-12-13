"""Bounded search for new certificates with exact replay before saving."""
import argparse
import gzip
import json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from tangent import rows_for,bounds,upper,cluster_rows
from verify79 import ARRAY,KEYS,offset,initial,scale,propagate,check,R,read_set

def weights(A):
    for k,row in enumerate(A):
        if max(row)<=0:
            return [(k,1)]
    matrix=np.array(A,dtype=float)
    norms=np.max(abs(matrix),axis=1)
    matrix/=norms[:,None]
    count=len(matrix)
    result=linprog(np.r_[np.zeros(count),-1],
                   A_ub=np.c_[matrix.T,np.ones(5)],b_ub=np.zeros(5),
                   A_eq=[np.r_[np.ones(count),0]],b_eq=[1],bounds=(0,None),method='highs')
    if not result.success:
        return None
    raw=result.x[:-1]/norms
    raw/=max(raw)
    for power in (9,14,20,35,65):
        integer=[(k,round(v*10**power)) for k,v in enumerate(raw) if v>0 and round(v*10**power)]
        if integer and all(sum(v*A[k][i] for k,v in integer)<=0 for i in range(5)):
            return integer
    return None

def search(word,mode,passes,depth):
    left,right=word.index('5'),word.rindex('5')
    middle=[j for j,c in enumerate(word) if c=='4'][1]
    axis=(0,20,27) if mode=='cluster' else (left,middle,right)
    q=offset(axis)
    def visit(l,h,d):
        if not propagate(word,l,h,passes):
            return []
        if mode=='cluster':
            rows=cluster_rows(word,l,h,scale)
        elif mode=='center':
            rows=rows_for(word,bounds(word,l,h,scale),scale)
        else:
            rows=rows_for(word,bounds(word,l,h,scale),scale,(0,-343,0,147,0,-21,0,1))
        cert=[]
        for signs in product([-1,1],repeat=5):
            item=weights(upper(rows,signs))
            if not item:break
            cert.append(item)
        if len(cert)==32:
            return ['lp',cert]
        if d==0 or h[q]-l[q]<=1:
            return None
        cut=(h[q]+l[q])//2
        hl=ARRAY.from_buffer_copy(h)
        lr=ARRAY.from_buffer_copy(l)
        hl[q]=lr[q]=cut
        a=visit(l,hl,d-1)
        if a is None:return None
        b=visit(lr,h,d-1)
        if b is None:return None
        return [axis,cut,a,b]
    l,h=initial(word)
    for k in KEYS:
        t=offset(k)
        l[t]*=scale//1024
        h[t]*=scale//1024
    tree=visit(l,h,depth)
    if tree is not None:
        data=[[],passes,mode,tree]
        check(word,data)
        return data

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('word')
    parser.add_argument('--mode',choices=['center','cluster','triple'],default='center')
    parser.add_argument('--passes',type=int,default=5,choices=range(1,65))
    parser.add_argument('--depth',type=int,default=4,choices=range(0,21))
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if args.word not in read_set('input.txt.gz'):parser.error('Expected an input word from stage 78')
    if args.mode=='cluster' and not args.word.endswith('6543210'):
        parser.error('Cluster mode requires the suffix 6543210')
    record=search(args.word,args.mode,args.passes,args.depth)
    if record is None:
        print('No certificate found with these settings.')
    else:
        with gzip.open(args.output,'xt') as stream:json.dump({args.word:record},stream)
        print('Verified',args.word)
