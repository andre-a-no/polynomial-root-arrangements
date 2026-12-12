"""Reproduce the scale-invariant exclusions and exercise both evaluators on rational examples."""
import ctypes
import gzip
import json
import subprocess
import sys
import tempfile
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from cells73 import signature, barrier, linear_barrier, features

ROOT = Path(__file__).resolve().parent
ARRAY = ctypes.c_int * (28**3)
KEYS = list(combinations(range(28),3))

def offset(key):
    i,j,k = key
    assert 0 <= i < j < k < 28
    return (i*28+j)*28+k

@lru_cache(None)
def native(source, symbol, argc):
    tmp = tempfile.TemporaryDirectory()
    out = Path(tmp.name)/'check.so'
    code=ROOT/source
    libs=[]
    if '--unbounded' in sys.argv:
        def inline(path):
            rows=[]
            for row in path.read_text().splitlines():
                if row.startswith('#include "'):
                    rows.append(inline(ROOT/row.split('"')[1]))
                else:rows.append(row)
            return '\n'.join(rows)
        s=inline(code).replace('constexpr Wide Inf=','const Wide Inf=')
        s=s.replace('return int(a/b-(a%b<0));','mpz_class q=a/b-(a%b<0);assert(q.fits_sint_p());return int(q.get_si());')
        for expr in ('(-a*width)/(b-a)','(-b*width)/(a-b)','(target-left)*width/(right-left)','(target-right)*width/(left-right)'):
            s=s.replace('int('+expr+')','checked_int('+expr+')')
        code=Path(tmp.name)/source
        code.write_text('#include <gmpxx.h>\n#include <cassert>\nstatic int checked_int(mpz_class v){assert(v.fits_sint_p());return int(v.get_si());}\n'+s.replace('__int128_t','mpz_class'))
        libs=['-fsanitize=undefined','-fno-sanitize-recover=undefined','-lgmpxx','-lgmp']
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',code,'-o',out,*libs],check=True)
    lib=ctypes.CDLL(str(out))
    fn=getattr(lib,symbol)
    ptr=ctypes.POINTER(ctypes.c_int)
    if argc==3:fn.argtypes=[ctypes.c_char_p,ptr,ctypes.c_int]
    elif argc==4:fn.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int]
    else:fn.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int,ctypes.c_int]
    fn.restype=ctypes.c_int
    return tmp,lib,fn

def propagate(w,l,h,mode):
    fine=bool(mode and mode[0][0] in ('fine78','learn78','ultra78','stable78'))
    size=(32768 if mode[0][0] in ('ultra78','stable78') else 8192) if fine else 1024
    for key in KEYS:
        t=offset(key)
        if l[t]>h[t] or l[t]>=size or h[t]<=0:return False
    if fine:
        assert len(mode)==1 and (mode[0][1] in (1,2) or mode[0]==['stable78',4] or mode[0]==('stable78',4))
        name='ultra78' if mode[0][0] in ('ultra78','stable78') else 'fine78'
        fn=native(name+'.cpp',name,4)[2]
        count=mode[0][1] if mode[0][0] in ('learn78','stable78') else 1
        style=2 if mode[0][0] in ('learn78','stable78') else mode[0][1]
        return all(fn(w.encode(),l,h,style) for _ in range(count))
    f=native('reciprocal63.cpp','reciprocal',5)[2]
    rounds=2
    if mode and mode[0][0]=='iterate':
        rounds=mode[0][1];assert type(rounds) is int and 2<=rounds<=16;mode=mode[1:]
    for _ in range(rounds):
        if not f(w.encode(),l,h,5,1):return False
        for name,rounds in mode:
            assert name in ('window76','chart76','weighted76','symmetric76','projective77','moments78') and rounds in (1,2)
            if not native(name+'.cpp',name,4)[2](w.encode(),l,h,rounds):return False
    return True

def initial(w):
    mags=[128*(6-int(c)) for c in w]
    l=[-v for v in mags];h=mags.copy()
    for i,v in ((w.index('6'),0),(w.index('5'),-128),(w.rindex('5'),128)):
        l[i]=h[i]=v
    D=(ctypes.c_int*(28*28))()
    for i in range(28):
        for j in range(28):
            v=h[j]-l[i]
            D[28*i+j]=v if i<j else min(v,0) if j<i else 0
    assert native('rank62.cpp','rank62',3)[2](w.encode(),D,4)
    low=ARRAY();high=ARRAY(*([1024]*(28**3)))
    for i,j,k in KEYS:
        t=offset((i,j,k))
        x,y=-D[28*j+i],D[28*i+j];u,v=-D[28*k+j],D[28*j+k]
        low[t]=1024*x//(x+v)
        high[t]=(1024*y+y+u-1)//(y+u)
    return low,high

def walk(w,l,h,tree,fine):
    if not propagate(w,l,h,fine):
        return 1
    if not tree:
        # A repeated application still encloses every realizable configuration.
        for _ in range(16):
            before=(bytes(l),bytes(h))
            if not propagate(w,l,h,fine):
                return 1
            if before==(bytes(l),bytes(h)):
                break
        raise AssertionError("No contradiction at a claimed leaf for "+w)
    key,v,left,right=tree
    t=offset(key)
    assert type(v) is int
    if h[t]<=v:return walk(w,l,h,left,fine)
    if l[t]>=v:return walk(w,l,h,right,fine)
    h1=ARRAY.from_buffer_copy(h);h1[t]=v
    l1=ARRAY.from_buffer_copy(l);l1[t]=v
    return 1+walk(w,l,h1,left,fine)+walk(w,l1,h,right,fine)

def check(w,data,mode):
    from interval77 import verify_seeds
    N,flip,seeds,tree=data
    assert type(flip) is bool and w<w[::-1] and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1))
    v=w[::-1] if flip else w
    l,h=initial(v)
    n=verify_seeds(v,N,seeds,l,h,offset)
    if mode and mode[0][0] in ('fine78','learn78','ultra78','stable78'):
        for key in KEYS:
            t=offset(key);factor=32 if mode[0][0] in ('ultra78','stable78') else 8;l[t]*=factor;h[t]*=factor
    return n,walk(v,l,h,tree,mode)

def controls(fine):
    # Polynomial roots are integers. The 28 disjoint rational intervals are
    # verified from scratch by evaluating the correct derivative at both ends.
    count=0;scale=(32768 if fine[0][0] in ('ultra78','stable78') else 8192) if fine and fine[0][0] in ('fine78','learn78','ultra78','stable78') else 1024
    for roots,Q,boxes in json.loads((ROOT/'results/controls.json').read_text()):
        c=[1]
        for x in roots:c=[a-x*b for a,b in zip(c+[0],[0]+c)]
        w=''.join(str(d) for a,b,d in boxes)
        assert len(roots)==7 and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1))
        assert all(a<b for a,b,d in boxes) and all(t[1]<v[0] for t,v in zip(boxes,boxes[1:]))
        for d in range(7):
            def val(x):
                y=0
                for j,coeff in enumerate(c):y=y*x+coeff*Q**j
                return y
            for a,b,k in boxes:
                if d==k:assert val(a)*val(b)<0
            c=[(len(c)-1-i)*t for i,t in enumerate(c[:-1])]
        for reflected in (False,True):
            zz=[(-b,-a,d) for a,b,d in reversed(boxes)] if reflected else boxes
            word=w[::-1] if reflected else w
            low=ARRAY();high=ARRAY(*([scale]*28**3))
            orig=[]
            for key in KEYS:
                i,j,k=key;t=offset(key)
                al,ah,_=zz[i];bl,bh,_=zz[j];cl,ch,_=zz[k]
                ln,ld=scale*(bl-ah),ch-al;hn,hd=scale*(bh-al),cl-ah
                low[t]=max(0,ln//ld);high[t]=min(scale,(hn+hd-1)//hd)
                orig.append((t,ln,ld,hn,hd))
            assert propagate(word,low,high,fine)
            for t,ln,ld,hn,hd in orig:
                assert low[t]*hd<=hn and high[t]*ld>=ln
            count+=1
    return count

def compute(records):
    modes=sorted({tuple(map(tuple,mode)) for mode,p in records.values()})
    controls_checked=[controls(mode) for mode in modes]
    counts={w:check(w,p,mode) for w,(mode,p) in records.items()}
    return dict(pairs=len(counts),cells=sum(n for n,v in counts.values()),nodes=sum(v for n,v in counts.values()),control_words=32 if modes else 0,control_runs=sum(controls_checked))
def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    with gzip.open(ROOT/'results/ratios.json.gz','rt') as f:records=json.load(f)
    print(json.dumps(compute(records),sort_keys=True))
if __name__=='__main__':main()
