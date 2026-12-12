"""Exact replay of stage 85 from the stage 84 partition."""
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
def build(source):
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
    return tmp,ctypes.CDLL(str(out))

@lru_cache(None)
def native(source, symbol, argc):
    tmp,lib=build(source)
    fn=getattr(lib,symbol)
    ptr=ctypes.POINTER(ctypes.c_int)
    if argc==3:fn.argtypes=[ctypes.c_char_p,ptr,ctypes.c_int]
    elif argc==4:fn.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int]
    elif argc==6:fn.argtypes=[ctypes.c_char_p,ptr,ptr,ctypes.c_int,ctypes.c_int,ctypes.c_int]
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
            from two85 import two
            assert not two(word,low,high,scale)
            from middle85 import middle_test
            assert not middle_test(word,low,high,scale)
            # For each linear inequality, interval evaluation must permit
            # a nonnegative value on the independently isolated real roots.
            gg=[(zz[i+1][0]-zz[i][1],zz[i+1][1]-zz[i][0]) for i in range(27)]
            for A,B in ((0,27),(0,20),(7,27)):
                for row in matrix(word,low,high,[A,B,0],True):
                    assert sum(t*pair[int(t>0)] for t,pair in zip(row,gg[A:B]))>=0
            count+=1
    return count

from itertools import product
from interval77 import verify_seeds
from collections import Counter
import csv,hashlib
scale=1<<24
R=ROOT/'results'

@lru_cache(None)
def kernel(code):
    assert code in ('axis','factors','hull')
    symbol='axis81check' if code=='axis' else 'factors81'
    return native('hull81.cpp',symbol,4)[2]

def propagate(w,l,h,passes,code='factors'):
    assert isinstance(passes,int) and 1<=passes<=64
    for key in KEYS:
        t=offset(key)
        if l[t]>h[t] or l[t]>=scale or h[t]<=0:return False
    return kernel(code)(w.encode(),l,h,passes)

from local83 import local
from mixed83 import mixed
from ratio83 import envelope

def matrix(w,l,h,p,mix):
    A,B,wide=p
    assert 0<=A<B<=27 and B-A>=4 and wide==0
    a=list((mixed if mix else local)(w,l,h,scale,*p))
    if '--cross' in sys.argv:
        from cross83 import check_rows
        check_rows(w,l,h,scale,A,B,wide,mix,a)
    return a

def combine(a,c):
    assert c and all(type(i)==type(t)==int and t>0 and 0<=i<len(a) for i,t in c)
    return [sum(t*a[i][j] for i,t in c) for j in range(len(a[0]))]

def tighten(w,l,h,param,stats,label):
    p,cuts=param
    A,B,wide=p
    a=matrix(w,l,h,p,label!='small')
    changes=[]
    for key,sg,value,c in cuts:
        if label!='projcut':key=[A,key,B]
        assert all(type(i)==int for i in key) and type(value)==int and sg in (-1,1)
        assert 0<value<scale
        q=offset(key)
        v=combine(a,c)
        x,y=envelope(key,v,l,h,scale,A,B)
        assert x*value+y*(scale-value)<=0 and (x-y)*sg>0
        if '--cross' in sys.argv:
            from cross83 import validate
            validate(key,v,l,h,scale,A,B,sg,value)
        if key[0]!=A or key[2]!=B:stats['interior_bounds']+=1
        stats['bound_certificates']+=1
        changes.append((q,sg,value))
    for q,sg,value in changes:
        if sg>0:l[q]=max(l[q],value)
        else:h[q]=min(h[q],value)

from controls80 import extended,row6

def dual(A,cert,stats):
    stats['dual_nodes']+=1
    if len(cert)==1:
        weights,=cert
        assert weights and all(type(k)==type(v)==int and 0<=k<len(A) and v>0 for k,v in weights)
        for i in range(len(A[0][0])):
            assert sum(v*max(row[i] for row in A[k]) for k,v in weights)<=0
        stats['dual_leaves']+=1
        return
    j,left,right=cert
    assert type(j)==int and 0<=j<len(A) and len(A[j])>=2
    original=A[j]
    m=len(original)//2
    A[j]=original[:m]
    dual(A,left,stats)
    A[j]=original[m:]
    dual(A,right,stats)
    A[j]=original

def orthants(rows,certificates,label,dim,stats):
    assert label in ('new','proofs')
    assert len(certificates)==(8 if dim==3 else 32)
    assert rows and all(r and all(len(v)==dim for v in r) for r in rows)
    prepared=[]
    for r in rows:
        options=[]
        for v in r:
            factor=1
            if label=='new':
                size=max(map(abs,v))
                if not size:continue
                factor=(1<<512)//size
                assert factor>0
            options.append(tuple(factor*x for x in v))
        assert options
        prepared.append(options)
    for sign,cert in zip(product([-1,1],repeat=min(5,dim)),certificates):
        if dim==6:sign=sign+(1,)
        A=[[tuple(x*s for x,s in zip(v,sign)) for v in r] for r in prepared]
        dual(A,cert,stats)
        stats['orthants']+=1

def walk(w,l,h,n,tree,stats,code,root=True):
    passes=n[0 if root else 1]
    stats['nodes']+=1
    if not propagate(w,l,h,passes,code):
        assert tree==[]
        stats['interval_leaves']+=1
        return
    if root and code=='hull':
        assert len(tree)==3 and tree[0]=='hull'
        _,cuts,tree=tree
        merge=native('hull81.cpp','hull81',6)[2]
        for j,(k,v) in enumerate(cuts):
            assert all(type(x)==int for x in k) and type(v)==int
            q=offset(k)
            assert l[q]<v<h[q]
            stats['hull_cuts']+=1
            if not merge(w.encode(),l,h,q,v,n[1]):
                assert tree==[] and j+1==len(cuts)
                stats['interval_leaves']+=1
                return
    if len(tree)==3:
        label,param,c=tree
        if label=='middle':
            from middle85 import middle_test
            assert type(c)==int and c>0
            assert middle_test(w,l,h,scale)==(param,c)
            stats['middle']+=1
            stats[param]+=1
            return
        if label=='two':
            from two85 import two
            assert type(param)==int and param>0 and not c
            assert two(w,l,h,scale)==param
            stats['two']+=1
            stats['two_parts']+=param
            return
        if label=='new':
            mode=param
            assert mode in ('center','triple','mirror','mirror6','full6','fullpaired','fullfive','quintic','middle5','unit','third','common3','root5','root4','stat5','double3','projected','triplepair','paired','balanced','outer','inner','three')
            if mode in ('outer','inner','three'):
                from compare85 import compare
                rows=compare(w,l,h,scale,mode)
                dim=5
            elif mode=='triplepair':
                from quintic84 import triplepair
                rows=triplepair(w,l,h,scale)
                dim=5
            elif mode in ('quintic','middle5','unit','third','common3','root5','root4','stat5','double3','projected'):
                from quintic84 import refrows,quintic,refs
                rows=(refrows if mode in refs else quintic)(w,l,h,scale,mode)
                dim=5
            elif mode.startswith('mirror'):
                if mode=='mirror6':assert w.endswith('6543210')
                from mirror81 import mirror
                rows=mirror(w,l,h,scale,mode)
                dim=3
            elif mode.startswith('full'):
                assert [i for i,d in enumerate(w) if d=='4'][1]<w.index('6')
                rows=row6(w,l,h,scale,mode)
                dim=6
            else:
                rows=extended(w,l,h,scale,mode)
                dim=5
            orthants(rows,c,label,dim,stats)
            stats[mode]+=1
            stats['coefficient_leaves']+=1
            return
        if label in ('small','bound','projcut'):
            tighten(w,l,h,param,stats,label)
            stats['tight_nodes']+=1
            walk(w,l,h,n,c,stats,code,False)
            return
        assert label in ('loc','mix','proj')
        v=combine(matrix(w,l,h,param,label!='loc'),c)
        assert max(v)<=0 and min(v)<0
        stats['gap_leaves']+=1
        return
    stats['splits']+=1
    key,v,left,right=tree
    assert len(key)==3 and all(type(x)==int for x in key)
    t=offset(key)
    assert type(v)==int and l[t]<v<h[t]
    hl=ARRAY.from_buffer_copy(h)
    hl[t]=v
    lr=ARRAY.from_buffer_copy(l)
    lr[t]=v
    walk(w,l,hl,n,left,stats,code,False)
    walk(w,lr,h,n,right,stats,code,False)

def check(w,data):
    seeds,n,code,tree=data
    reverse=(code=='reversed')
    if reverse:w=w[::-1];code='factors'
    assert len(n)==2 and all(type(v)==int and 1<=v<=64 for v in n)
    assert len(w)==28 and [w.count(str(i)) for i in range(7)]==list(range(7,0,-1))
    l,h=initial(w)
    cells=verify_seeds(w,1024,seeds,l,h,offset)
    for k in KEYS:
        q=offset(k)
        l[q]*=scale//1024
        h[q]*=scale//1024
    stats=Counter(cells=cells,seeds=len(seeds))
    stats[code]+=1
    if reverse:stats['reversed']+=1
    stats['pairs_cluster' if w.endswith('6543210') else 'pairs_other']+=1
    walk(w,l,h,n,tree,stats,code)
    assert stats['splits']+1==stats['gap_leaves']+stats['interval_leaves']+stats['coefficient_leaves']+stats['two']+stats['middle']
    stats['using_quintic' if stats['middle5']+stats['quintic'] else 'other_pairs']+=1
    stats['pairs_with_bounds' if stats['bound_certificates'] else 'pairs_no_bounds']+=1
    stats['pairs_with_splits' if stats['splits'] else 'pairs_no_splits']+=1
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
    stats['controls']=controls(max(max(d[1]) for d in data.values()))
    kernel('axis')
    if any(d[2]=='hull' for d in data.values()):native('hull81.cpp','hull81',6)
    native('rank62.cpp','rank62',3)
    if '--parallel' in sys.argv:
        import multiprocessing
        with multiprocessing.get_context('fork').Pool(4) as pool:
            for record in pool.imap_unordered(checked,data.items()):
                stats.update(record)
    else:
        for record in data.items():stats.update(checked(record))
    from positive85 import test
    from algebra85 import identities
    stats['identity_tests']=identities()
    from lower85 import validate
    stats['lower_validation']=validate()
    summary=dict(stats)
    summary["positive_tests"]=test()
    return summary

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
    assert digest(R/'input.txt.gz')=='5d9342246efa71af785699650fd26a9963333524f5dc37de97ddd295950bdb95'
    assert digest(R/'input.tsv')=='4765ec08f7df6c4f4b499641bc90f2daa0a986990a5d252b3fd67c3efde6a6f5'
    assert digest(R/'positive.txt.gz')=='de23480b6b2fe4ee8ba143b1cf790b65bc3db377535a49254e55802776885b6d'
    known=read_set('positive.txt.gz')
    base=read_set('input.txt.gz')
    assert len(known)==104792 and known==both(known)
    assert len(base)==28 and all(w<w[::-1] for w in base)
    assert known.isdisjoint(both(base)) and len(known)+2*len(base)==104848
    direct=set(json.load(gzip.open(R/'proofs.json.gz','rt')))
    assert direct==base and len(direct)==stats['pairs']
    rem=base-direct
    closed=base-rem
    prior=Counter(map(tail,both(base)))
    confirmed=Counter(map(tail,known))
    remaining=Counter(map(tail,both(rem)))
    table=['tail\tcertified_oriented\tunknown_oriented\tstatus85\tstatus84']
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
        assert status==row['status84']
        if prior[t]>0 and not remaining[t]:newly_closed.append(t)
        statuses[status]+=1
        table.append('\t'.join(map(str,(t,confirmed[t],remaining[t],status,row['status84']))))
    open_pairs=sum(tail(w) in pending or tail(w[::-1]) in pending for w in rem)
    assert not pending and len(newly_closed)==38-len(remaining) and len(tails)==2706
    assert all(t[::-1] in tails and confirmed[t]==confirmed[t[::-1]] and remaining[t]==remaining[t[::-1]] for t in tails)
    assert all(confirmed[t] for t in remaining)
    assert prior.total()==56 and confirmed.total()==104792
    statuses['unresolved']=0
    summary=dict(stage=85,lower=len(known),upper=len(known)+2*len(rem),gap=2*len(rem),
                 remaining_canonical=len(rem),canonical_exclusions=len(closed),gain=2*len(closed),
                 graph=len(closed)-len(direct),geometry=stats,
                 families_with_open_counts=len(remaining),
                 newly_exact_oriented_families=len(newly_closed),
                 family_status=dict(statuses),remaining_in_open_families=open_pairs,
                 newly_closed_oriented_families=newly_closed)
    assert summary['upper']+summary['gain']==104848
    return summary,closed,rem,'\n'.join(table)+'\n'

def family_register():
    # Keep words as strings, including all leading zeros.
    with (R/'input.tsv').open() as source:
        exact={r['tail'] for r in csv.DictReader(source,delimiter='\t') if int(r['unknown_oriented'])>0}
    examples={}
    for w in sorted(read_set('positive.txt.gz')):
        examples.setdefault(tail(w),w)
    rows=[]
    for row in csv.DictReader((R/'derivative_families.tsv').read_text().splitlines(),delimiter='\t'):
        t=row['tail']
        lo,extra=int(row['certified_oriented']),int(row['unknown_oriented'])
        assert bool(lo)==bool(t in examples)
        assert row['status85']==('extends' if lo else 'does_not_extend')
        rows.append((t,'да' if lo else 'нет',str(lo),str(lo+extra),str(extra),examples.get(t,''),'да' if int(row['unknown_oriented'])==0 and row['tail'] in exact else 'нет'))
    title=('Слово степени 6','Продолжается','Минимум продолжений','Максимум продолжений','Открытых слов','Пример продолжения','Число продолжений уточнено до точного на этапе 85')
    return ''.join('\t'.join(row)+'\n' for row in [title]+rows)

def check_parent():
    import zipfile
    parent=ROOT/'stage84.zip'
    assert digest(parent)=='d41d560a88e7a2db85e582d22a9caa58b0dc977f6a379460d145ad670614b3da'
    with zipfile.ZipFile(parent) as z:
        prefix='rolle7_stage84/results/'
        assert z.read(prefix+'unresolved_canonical.txt.gz')==(R/'input.txt.gz').read_bytes()
        assert z.read(prefix+'derivative_families.tsv')==(R/'input.tsv').read_bytes()
        assert z.read(prefix+'positive.txt.gz')==(R/'positive.txt.gz').read_bytes()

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
    assert family_register()==(R/'Rolle_degree6_extensions_stage85.tsv').read_text()
    if '--parent' in sys.argv:check_parent()
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
