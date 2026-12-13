"""Find and independently check a ratio-tree certificate for a specified open word."""
import argparse
import ctypes as ct
import gzip
import json
import subprocess
import tempfile
from array import array
from itertools import combinations
from pathlib import Path
from compact77 import ARRAY,ROOT,initial,offset,propagate,check
from cone73 import rays
from cells73 import features,signature

def mask_engine(directory,n):
    binary=directory/'generate';so=directory/'lookup.so';flags=['g++','-std=c++17','-O3',f'-DCELLS={n}',f'-DDEPTH={n.bit_length()-1}']
    subprocess.run(flags+[ROOT/'search/build_masks.cpp','-o',binary],check=True)
    subprocess.run(flags+['-fPIC','-shared',ROOT/'search/lookup.cpp','-o',so],check=True)
    signed=rays()
    masks=directory/'endpoints';polys=directory/'polynomials';output=directory/'features'
    masks.write_bytes(array('H',(v for p,n,c in signed for v in (p,n))).tobytes())
    polys.write_bytes(array('i',(v for p,n,c in signed for v in c)).tobytes())
    subprocess.run([binary,polys,output],check=True)
    lib=ct.CDLL(str(so));lib.init(str(masks).encode(),str(output).encode())
    return lib
def search(word,n,depth,lib):
    signatures=(ct.c_int*28)(*(sum(1<<j if s>0 else 256<<j if s<0 else 0 for j,s in enumerate(signature(word,i))) for i in range(28)))
    lower,upper=ARRAY(),ARRAY();lib.word(signatures,lower,upper)
    l,h=initial(word);data=[];fs=list(features());unit=1024//n
    for key in combinations(range(28),3):
        q=offset(key);a,b=lower[q],upper[q]
        if a*unit<=l[q] and b*unit>=h[q]:continue
        proof=(ct.c_ubyte*n)();lib.proof(*(signatures[i] for i in key),proof)
        if a*unit>l[q]:data.append([key,1,a,[fs[proof[j]] for j in range(a)]]);l[q]=a*unit
        if b*unit<h[q]:data.append([key,-1,b,[fs[proof[j]] for j in range(b,n)]]);h[q]=b*unit
    mode=[('projective77',2),('window76',2),('chart76',1),('weighted76',1)]
    a,b=word.index('5'),word.rindex('5');j4=[i for i,c in enumerate(word) if c=='4'][1]
    keys=list(dict.fromkeys([(a,j4,b)]+[(a,i,b) for i in range(a+1,b) if word[i]!='6']))
    def visit(lo,hi,remaining):
        if not propagate(word,lo,hi,mode):return []
        if not remaining:return None
        candidates=[]
        for key in keys:
            q=offset(key)
            if hi[q]-lo[q]<4:continue
            val=(hi[q]+lo[q])//2
            left=ARRAY.from_buffer_copy(hi);left[q]=val
            right=ARRAY.from_buffer_copy(lo);right[q]=val
            good1=propagate(word,ARRAY.from_buffer_copy(lo),ARRAY.from_buffer_copy(left),mode)
            good2=propagate(word,ARRAY.from_buffer_copy(right),ARRAY.from_buffer_copy(hi),mode)
            candidates.append((good1+good2,-(hi[q]-lo[q]),key,val,good1,good2))
            if not (good1 and good2):break
        if not candidates:return None
        _,_,key,val,good1,good2=min(candidates);q=offset(key)
        lh=ARRAY.from_buffer_copy(hi);lh[q]=val
        rl=ARRAY.from_buffer_copy(lo);rl[q]=val
        t1=visit(ARRAY.from_buffer_copy(lo),lh,remaining-1) if good1 else []
        if t1 is None:return None
        t2=visit(rl,ARRAY.from_buffer_copy(hi),remaining-1) if good2 else []
        if t2 is not None:return [key,val,t1,t2]
    tree=visit(l,h,depth)
    if tree is None:return None
    return mode,[n,False,data,tree]
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('word');parser.add_argument('--grid',type=int,choices=(64,256,1024),default=256);parser.add_argument('--depth',type=int,default=5);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    with gzip.open(ROOT/'results/unresolved_canonical.txt.gz','rt') as f:available={s.strip() for s in f}
    if args.word not in available:parser.error('word must belong to the canonical remainder')
    if not 0<=args.depth<=20:parser.error('depth must be between 0 and 20')
    with tempfile.TemporaryDirectory() as directory:
        lib=mask_engine(Path(directory),args.grid);found=search(args.word,args.grid,args.depth,lib)
    if found:
        mode,data=found;print('verified cells / nodes',check(args.word,data,mode))
        with gzip.open(args.output,'xt') as stream:json.dump({args.word:found},stream,separators=(',',':'))
    else:print('The bounded search did not find a certificate.')
if __name__=='__main__':main()
