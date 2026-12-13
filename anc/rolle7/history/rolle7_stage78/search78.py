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
from compact78 import ARRAY,ROOT,initial,offset,propagate,check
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
def richer_engine(directory):
    code=ROOT/'search';prog=directory/'limits';dll=directory/'pairs.so';table=directory/'pairs.bin'
    subprocess.run(['g++','-O3','-std=c++17',code/'raylimits.cpp','-o',prog],check=True)
    subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',code/'pair.cpp','-o',dll],check=True)
    weights=[tuple(map(int,line.split())) for line in (code/'weights.txt').read_text().splitlines()]
    subprocess.run([prog,code/'weights.txt',directory/'polynomials',table],check=True)
    lib=ct.CDLL(str(dll));lib.init(str(directory/'endpoints').encode(),str(table).encode(),len(weights))
    return lib,weights

def complements():
    out={}
    def reverse(v):
        return sum((1<<j if x>0 else 256<<j if x<0 else 0) for j in range(8)
                   for x in [(((v>>j)&1)-((v>>(j+8))&1))*(-1)**(7+j)])
    with gzip.open(ROOT/'search/linear_separators.jsonl.gz','rt') as stream:
        for line in stream:
            p,sg,old,first,separators=json.loads(line)
            out[tuple(p),sg]=(first,separators)
            flipped=tuple(reverse(v) for v in reversed(p))
            out[flipped,-sg]=(64-first,[['L',*(x*(-1)**(7+j) for j,x in enumerate(f[1:]))] for f in separators])
    return out

def search(word,scale,depth,lib,rich,weights):
    from itertools import groupby
    n=1024
    signatures=(ct.c_int*28)(*(sum(1<<j if s>0 else 256<<j if s<0 else 0 for j,s in enumerate(signature(word,i))) for i in range(28)))
    lower,upper,rl,rh=ARRAY(),ARRAY(),ARRAY(),ARRAY()
    lib.word(signatures,lower,upper);rich.word(signatures,rl,rh)
    l,h=initial(word);selected=[];atlas=complements();fs=list(features())
    for key in combinations(range(28),3):
        q=offset(key);p=tuple(signatures[i] for i in key)
        for sg,v0,v1 in ((1,lower[q],rl[q]),(-1,upper[q],rh[q])):
            use_pair=sg*(v1-v0)>0;v=v1 if use_pair else v0
            cut=v;extension=None
            if (p,sg) in atlas:
                start,tail=atlas[p,sg];end=16*(start+sg*len(tail))
                if sg*(v-16*start)>=0 and sg*(end-v)>0:cut=end;extension=(start,tail)
            if (sg==1 and cut>l[q]) or (sg==-1 and cut<h[q]):
                selected.append((key,p,sg,v,cut,use_pair,extension))
                if sg==1:l[q]=cut
                else:h[q]=cut
    for key in combinations(range(28),3):
        q=offset(key);l[q]*=scale//1024;h[q]*=scale//1024
    mode=[('fine78' if scale==8192 else 'ultra78',1)]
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
    data=[]
    for key,p,sg,v,cut,use_pair,extension in selected:
        if use_pair:
            buf=(ct.c_int*256)();rich.proof(*p,buf);features_used=[]
            for cell in (range(v//16) if sg==1 else range(v//16,64)):
                a,b,eps,t=buf[4*cell:4*cell+4];num,den=weights[t];vec=[0]*8;vec[a]=eps*den;vec[b]=num
                features_used.extend([['L',*vec]]*16)
        else:
            buf=(ct.c_ubyte*n)();lib.proof(*p,buf)
            features_used=[fs[buf[j]] for j in (range(v) if sg==1 else range(v,n))]
        if extension:
            start,tail=extension
            rows=[f for f in (tail if sg==1 else reversed(tail)) for j in range(16)]
            features_used=(features_used[:16*start]+rows) if sg==1 else (rows+features_used[16*start-v:])
        data.append([key,sg,cut,{'runs':[[sum(1 for _ in group),f] for f,group in groupby(features_used)]}])
    return mode,[n,False,data,tree]
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('word');parser.add_argument('--scale',type=int,choices=(8192,32768),default=8192);parser.add_argument('--depth',type=int,default=5);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    with gzip.open(ROOT/'results/unresolved_canonical.txt.gz','rt') as f:available={s.strip() for s in f}
    if args.word not in available:parser.error('word must belong to the canonical remainder')
    if not 0<=args.depth<=20:parser.error('depth must be between 0 and 20')
    with tempfile.TemporaryDirectory() as directory:
        lib=mask_engine(Path(directory),1024);rich,weights=richer_engine(Path(directory))
        found=search(args.word,args.scale,args.depth,lib,rich,weights)
    if found:
        mode,data=found;print('verified cells / nodes',check(args.word,data,mode))
        with gzip.open(args.output,'xt') as stream:json.dump({args.word:found},stream,separators=(',',':'))
    else:print('The bounded search did not find a certificate.')
if __name__=='__main__':main()
