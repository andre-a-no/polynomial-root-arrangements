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
        original=code.read_text()
        assert '__int128_t' in original
        code=Path(tmp.name)/source
        original=original.replace('return int(a/b-(a%b<0));','mpz_class q=a/b-(a%b<0);assert(q.fits_sint_p());return int(q.get_si());')
        code.write_text('#include <gmpxx.h>\n'+original.replace('__int128_t','mpz_class'))
        libs=['-lgmpxx','-lgmp']
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',code,'-o',out,*libs],check=True)
    lib=ctypes.CDLL(str(out))
    fn=getattr(lib,symbol)
    ptr=ctypes.POINTER(ctypes.c_int)
    if argc==3:fn.argtypes=[ctypes.c_char_p,ptr,ctypes.c_int]
    elif argc==4:fn.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int]
    else:fn.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int,ctypes.c_int]
    fn.restype=ctypes.c_int
    return tmp,lib,fn

def propagate(w,l,h,fine):
    if fine=='moment':
        f=native('moment75.cpp','moments75',4)[2]
        g=native('reciprocal63.cpp','reciprocal',5)[2]
        for _ in range(3):
            if not g(w.encode(),l,h,4,1) or not f(w.encode(),l,h,2):return False
        return True
    f='reciprocal75.cpp' if fine else 'reciprocal63.cpp'
    return bool(native(f,'reciprocal',5)[2](w.encode(),l,h,8,1))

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
        assert tree==[]
        return 1
    key,v,left,right=tree;t=offset(key)
    assert l[t]<v<h[t]
    h1=ARRAY.from_buffer_copy(h);h1[t]=v
    l1=ARRAY.from_buffer_copy(l);l1[t]=v
    return 1+walk(w,l,h1,left,fine)+walk(w,l1,h,right,fine)

def check(w,data,fine):
    mirror=fine=="mirror";oriented=w[::-1] if mirror else w
    if mirror:fine=False
    seeds,tree=data;low,high=initial(oriented);n=0
    assert w<w[::-1] and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1))
    for key,sg,v,proofs in seeds:
        t=offset(key);a,b,c=[signature(w,i) for i in key]
        assert type(v) is int and 0<=v<=16 and sg in (-1,1)
        cells=range(v) if sg==1 else range(v,16)
        assert len(proofs)==len(cells)
        for m,f in zip(cells,proofs):
            if f[0]=='L':assert linear_barrier(a,b,c,m,16,tuple(f[1:]))
            else:assert tuple(f) in features() and barrier(a,b,c,m,16,tuple(f))
            n+=1
        if mirror:
            t=offset(tuple(27-z for z in reversed(key)));sg=-sg;v=16-v
        if sg==1:low[t]=max(low[t],v*64)
        else:high[t]=min(high[t],v*64)
    if fine is True:
        low=ARRAY(*(2*x for x in low));high=ARRAY(*(2*x for x in high))
    return n,walk(oriented,low,high,tree,fine)

def controls(fine):
    # Polynomial roots are integers. The 28 disjoint rational intervals are
    # verified from scratch by evaluating the correct derivative at both ends.
    count=0;scale=2048 if fine is True else 1024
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

def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    with gzip.open(ROOT/'results/ratios.json.gz','rt') as f:records=json.load(f)
    counts={}
    for w,(typ,pr) in records.items():
        if typ in ('ratio','fine','moment','mirror'):counts[w]=check(w,pr,typ if typ in ('moment','mirror') else typ=='fine')
    normal=controls(False)
    fine=controls(True) if any(v[0]=='fine' for v in records.values()) else 0
    moments=controls('moment') if any(v[0]=='moment' for v in records.values()) else 0
    print(json.dumps(dict(moment_controls=moments,pairs=len(counts),cells=sum(x for x,y in counts.values()),nodes=sum(y for x,y in counts.values()),ordinary_controls=normal,fine_controls=fine)))
if __name__=='__main__':main()
