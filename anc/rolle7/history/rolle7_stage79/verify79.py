"""Replay stage 79 certificates, the graph and the entire stage-78 partition."""
import ctypes
import gzip
import json
import subprocess
import sys
import tempfile
from functools import lru_cache
from itertools import combinations
from pathlib import Path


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

def controls(passes):
    # Polynomial roots are integers. The 28 disjoint rational intervals are
    # verified from scratch by evaluating the correct derivative at both ends.
    count=0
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
            assert propagate(word,low,high,passes)
            for t,ln,ld,hn,hd in orig:
                assert low[t]*hd<=hn and high[t]*ld>=ln
            count+=1
    return count

from tangent import rows_for,bounds,cluster_rows,upper
from itertools import product
from interval77 import verify_seeds
from collections import Counter
import csv,hashlib
scale=1<<24
R=ROOT/'results'

def propagate(w,l,h,passes):
    assert isinstance(passes,int) and 1<=passes<=64
    for key in KEYS:
        t=offset(key)
        if l[t]>h[t] or l[t]>=scale or h[t]<=0:return False
    return native('precise79.cpp','precise79',4)[2](w.encode(),l,h,passes)

def orthants(rows,certificates):
    assert len(certificates)==32
    for sign,cert in zip(product([-1,1],repeat=5),certificates):
        A=upper(rows,sign)
        assert cert and all(type(k)==type(v)==int and 0<=k<len(A) and v>0 for k,v in cert)
        for i in range(5):
            assert sum(v*A[k][i] for k,v in cert)<=0

def walk(w,l,h,n,mode,tree,stats):
    stats['nodes']+=1
    if not propagate(w,l,h,n):
        assert tree==[]
        stats['interval_leaves']+=1
        return
    if len(tree)==2 and tree[0]=='lp':
        if isinstance(mode,list):
            from quadratic import quadratic_rows
            rows=quadratic_rows(w,l,h,scale,mode)
        elif mode=='cluster':
            rows=cluster_rows(w,l,h,scale)
        elif mode=='center':
            rows=rows_for(w,bounds(w,l,h,scale),scale)
        elif mode=='triple':
            rows=rows_for(w,bounds(w,l,h,scale),scale,(0,-343,0,147,0,-21,0,1))
        else:
            raise ValueError(mode)
        orthants(rows,tree[1])
        stats['coefficient_leaves']+=1
        return
    key,v,left,right=tree
    t=offset(key)
    assert type(v)==int and l[t]<v<h[t]
    hl=ARRAY.from_buffer_copy(h)
    hl[t]=v
    lr=ARRAY.from_buffer_copy(l)
    lr[t]=v
    walk(w,l,hl,n,mode,left,stats)
    walk(w,lr,h,n,mode,right,stats)

def check(w,data):
    seeds,n,mode,tree=data
    assert len(w)==28 and [w.count(str(i)) for i in range(7)]==list(range(7,0,-1))
    l,h=initial(w)
    cells=verify_seeds(w,1024,seeds,l,h,offset)
    for k in KEYS:
        q=offset(k)
        l[q]*=scale//1024
        h[q]*=scale//1024
    stats=Counter(cells=cells)
    walk(w,l,h,n,mode,tree,stats)
    if isinstance(mode,list):mode='quadratic'
    stats[mode if stats['coefficient_leaves'] else 'interval_only']=1
    return stats

def checked(item):
    w,d=item
    try:
        return check(w,d)
    except Exception as e:
        raise ValueError(w) from e

def replay():
    if not __debug__:raise RuntimeError('Enable assertions')
    data=json.load(gzip.open(R/'proofs.json.gz','rt'))
    stats=Counter(pairs=len(data))
    stats['controls']=controls(max(d[1] for d in data.values()))
    native('rank62.cpp','rank62',3)
    if '--parallel' in sys.argv:
        import multiprocessing
        with multiprocessing.get_context('fork').Pool(4) as pool:
            for record in pool.imap_unordered(checked,data.items()):
                stats.update(record)
    else:
        for record in data.items():stats.update(checked(record))
    return dict(stats)

def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def read_set(name):
    with gzip.open(R/name,'rt') as f:
        rows=f.read().splitlines()
    assert rows==sorted(set(rows))
    return set(rows)

def both(words):
    return words|{w[::-1] for w in words}

def tail(w):
    return ''.join(str(int(c)-1) for c in w if c!='0')

def partition(stats):
    from graph68 import replay as graph
    assert digest(R/'input.txt.gz')=='58a2c26acb103fd032001497d4c6cc0403ff7531989619d92def7d2cebae4270'
    assert digest(R/'input.tsv')=='60367400540af03056b2cf4c13f9da1768e520772f9212c630884eeed362ea78'
    assert digest(R/'positive.txt.gz')=='de23480b6b2fe4ee8ba143b1cf790b65bc3db377535a49254e55802776885b6d'
    known=read_set('positive.txt.gz')
    base=read_set('input.txt.gz')
    assert len(known)==104792 and known==both(known)
    assert len(base)==734 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(both(base)) and len(known)+2*len(base)==106260
    direct=set(json.load(gzip.open(R/'proofs.json.gz','rt')))
    assert direct<=base and len(direct)==stats['pairs']
    rem=base-direct
    for wave in json.loads((R/'graphs.json').read_text()):
        assert set(wave)<=rem
        full=both(rem)
        for word,(program,count) in wave.items():
            assert count>0 and graph(word,program,known,full)==count
        rem=rem-set(wave)
    closed=base-rem
    prior=Counter(map(tail,both(base)))
    confirmed=Counter(map(tail,known))
    remaining=Counter(map(tail,both(rem)))
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus79\tstatus78']
    statuses=Counter()
    newly_closed=[]
    pending=set()
    with (R/'input.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    tails={row['tail'] for row in rows}
    assert len(tails)==len(rows)==2706 and set(prior)|set(confirmed)<=tails
    for row in rows:
        t=row['tail']
        assert prior[t]==int(row['unknown_oriented'])
        assert confirmed[t]==int(row['certified_oriented'])
        status='extends' if confirmed[t] else 'unresolved' if remaining[t] else 'does_not_extend'
        if status=='unresolved':pending.add(t)
        if status!=row['status78']:
            assert row['status78']=='unresolved' and status=='does_not_extend'
            newly_closed.append(t)
        statuses[status]+=1
        table.append('\t'.join(map(str,(t,confirmed[t],remaining[t],status,row['status78']))))
    open_pairs=sum(tail(w) in pending or tail(w[::-1]) in pending for w in rem)
    summary=dict(stage=79,lower=len(known),upper=len(known)+2*len(rem),gap=2*len(rem),
                 remaining_canonical=len(rem),canonical_exclusions=len(closed),gain=2*len(closed),
                 graph=len(closed)-len(direct),geometry=stats,
                 family_status=dict(statuses),remaining_in_open_families=open_pairs,
                 newly_closed_oriented_families=newly_closed)
    assert summary['upper']+summary['gain']==106260
    return summary,closed,rem,'\n'.join(table)+'\n'

def check_parent():
    import zipfile
    parent=ROOT/'stage78.zip'
    assert digest(parent)=='cec11e0cb4271e6f5cfe965f2b9dbcb45576b242b2fc4f0b5c39564d00195aa1'
    with zipfile.ZipFile(parent) as z:
        prefix='rolle7_stage78/results/'
        assert z.read(prefix+'unresolved_canonical.txt.gz')==(R/'input.txt.gz').read_bytes()
        assert z.read(prefix+'derivative_families.tsv')==(R/'input.tsv').read_bytes()
        with tempfile.TemporaryDirectory() as td:
            z.extractall(td)
            sys.path.insert(0,str(Path(td)/'rolle7_stage78'))
            from base78 import positives
            assert positives()==read_set('positive.txt.gz')
            sys.path.pop(0)

def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1)
        assert digest(ROOT/name)==h,name
    stats=replay()
    result,x,u,table=partition(stats)
    assert result==json.loads((ROOT/'summary.json').read_text())
    assert x==read_set('excluded_canonical.txt.gz')
    assert u==read_set('unresolved_canonical.txt.gz')
    assert table==(R/'derivative_families.tsv').read_text()
    if '--parent' in sys.argv:check_parent()
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
