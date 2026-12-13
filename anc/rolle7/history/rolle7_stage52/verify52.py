"""Audit the new strict-word exclusions from the immutable stage 51 archive."""
from layout52 import *
from check52 import initial,harmonic,moment_matrix,verify_brackets,verify_shape,check_farkas
from verify51 import tag
from verify50 import normalized,tree_headers
from support50 import check as old_shape
from prev_restore44 import signature
from controls import verify as check_positive
from positive_checks import check_all
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import subprocess,csv,argparse
def family(base,excluded,pos):
    def incid(ws):return Counter(signature(z)[0] for w in ws for z in [w,w[::-1]])
    base0,ex,p=map(incid,(base,excluded,pos));states=Counter();opened=set()
    out=['tail\tcertified_oriented\tunknown_oriented\tstatus52\tstatus51']
    with (S51/'results/derivative_families.tsv').open()as f:rows=list(csv.DictReader(f,delimiter='\t'))
    assert len({r['tail'] for r in rows})==len(rows)==2706
    for row in rows:
        t=row['tail'];assert int(row['unknown_oriented'])==base0[t]
        known=int(row['certified_oriented'])+p[t];unknown=base0[t]-ex[t]-p[t];assert unknown>=0
        s='extends' if known else 'unresolved' if unknown else 'does_not_extend'
        if s=='unresolved':opened.add(t)
        states[s]+=1;out.append(f"{t}\t{known}\t{unknown}\t{s}\t{row['status51']}")
    n=sum(any(signature(z)[0] in opened for z in [w,w[::-1]]) for w in set(base)-set(excluded)-set(pos))
    return '\n'.join(out)+'\n',dict(states),n
def compile_bins(root,tmp,needed):
    bins={}
    for kind in sorted(needed):
        src={'chart':S50/'replay_chart.cpp','fine':root/'fine/replay_grid.cpp','full':root/'replay_full.cpp'}[kind]
        binary=tmp/(kind+'.out');args=['g++','-O3','-std=c++17','-I',str(S49),str(src)]
        if kind=='fine':args+=['-lgmpxx','-lgmp']
        subprocess.run([*args,'-o',str(binary)],check=True);bins[kind]=binary
    return bins
def verify(root,workers=4):
    assert __debug__ and workers>=1
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1);assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    m=json.loads((root/'summary.json').read_text());prev=json.loads((S51/'summary.json').read_text())
    assert [prev[k] for k in ('lower','upper','gap','remaining_canonical')]==[104792,113020,8228,4114]
    before=words();base=set(before);assert len(base)==4114 and sorted(base)==before
    assert all(w<w[::-1] and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1)) for w in base)
    ds={};allproved=set()
    for name in MODES:
        tested=lines(root/'runs'/(name+'.targets.gz'));found=lines(root/'runs'/(name+'.found.gz'))
        assert tested==sorted(set(tested)) and found==sorted(set(found)) and set(found)<=set(tested)<=base
        ds[name]=set(found)-allproved;allproved.update(found)
        assert [len(tested),len(found),len(ds[name])]==m['passes'][name]
    posrows=list(map(json.loads,(root/'results/positive.jsonl').read_text().splitlines()));pos=set()
    for r in posrows:
        w=r['word'];assert w in base-allproved-pos;check_positive(w,r['certificate']);pos.add(w)
    assert check_all(posrows)==len(pos)
    rem=base-allproved-pos;lower=104792+2*len(pos);upper=113020-2*len(allproved)
    assert hi_lo(m)==(lower,upper,upper-lower,len(rem),len(allproved),len(pos)) and upper-lower==2*len(rem) and 8228-m['gap']==m['gain']
    assert sorted(rem)==lines(root/'results/unresolved_canonical.txt.gz') and sorted(allproved)==lines(root/'results/excluded_canonical.txt.gz')
    fam,fs,n=family(base,allproved,pos);assert fam==(root/'results/derivative_families.tsv').read_text() and fs==m['family_status'] and n==m['remaining_in_open_families']
    old={}
    for f in [S50/'runs/chart.multipliers.jsonl.gz',*sorted((S51/'newlp').glob('*.gz'))]:
        with gzip.open(f,'rt')as h:
            for w,proof in map(json.loads,h):
                if w in ds['fine_a']:old[w]=old_shape(w,proof,True)
    certs=list(map(json.loads,lines(root/'results/certificates.jsonl.gz')))
    assert len(certs)==len({r['word'] for r in certs})==len(allproved) and {r['word'] for r in certs}==allproved
    cuts={};br={};cross={};linear=0
    for rec in certs:
        w,mode=rec['word'],rec['mode'];kind,phase,rev=MODES[mode];assert w in ds[mode]
        z,flip=tag(w,rev)
        if phase=='old':bounds=old[w]
        else:
            A,E=initial(w)
            if phase=='harm':A=harmonic(w,A,E,rec['ratios'])
            if phase=='mom':A=moment_matrix(w,A,E,rec['ratios'])
            if phase=='bracket':br[(mode,z)]=(w[::-1] if flip else w,verify_brackets(w,A,E,rec['ratios'],flip))
            if kind=='linear':check_farkas(A,E,rec['farkas']);linear+=1;continue
            bounds=verify_shape(w,A,E,rec['support'])
        if kind=='cross4':cross[w]=(mode,bounds);continue
        f=64 if kind=='fine' else 1;cuts[(mode,z)]=[(*r[:3],r[3]*f) for r in normalized(bounds,flip)]
    print('Verified',linear,'linear contradictions. Checked all duals used by',len(cuts),'parameter covers.',flush=True)
    jobs=[];totalnodes=0
    for mode,(kind,phase,rev) in MODES.items():
        if kind in ('linear','cross4'):continue
        by={tag(w,rev)[0]:w for w in base};assert len(by)==len(base);confirmed=set()
        for f in sorted((root/'runs'/mode).glob('*.proof.gz')):
            raw=gzip.decompress(f.read_bytes());ids=tree_headers(raw);assert ids and all(z[0]==f.name.split('.')[0] for z in ids)
            totalnodes+=len(raw.splitlines())-len(ids)
            ws={by[z] for z in ids};assert not ws&confirmed;confirmed.update(ws);jobs.append((mode,kind,f,ids))
        assert confirmed==ds[mode]
    assert totalnodes==m['proof_nodes']
    with TemporaryDirectory()as d:
        tmp=Path(d);bins=compile_bins(root,tmp,{j[1] for j in jobs})
        def job(item):
            mode,kind,f,ids=item;stem=tmp/(mode+f.name.split('.')[0])
            src=stem.with_suffix('.proof');src.write_bytes(gzip.decompress(f.read_bytes()));out=stem.with_suffix('.ok')
            cf=stem.with_suffix('.cuts');lf=[];bf=[]
            for z in ids:
                rs=cuts[(mode,z)];lf.append(' '.join(map(str,[*z,len(rs)]))+'\n'+''.join(' '.join(map(str,r))+'\n' for r in rs))
                if kind=='full':
                    w,rows=br[(mode,z)];bf.append(' '.join(map(str,[*z,w,len(rows)]))+'\n'+''.join(' '.join(map(str,r))+'\n' for r in rows))
            cf.write_text(''.join(lf));args=[bins[kind],src,out,cf]
            if kind=='full':f2=stem.with_suffix('.bounds');f2.write_text(''.join(bf));args.append(f2)
            subprocess.run(args,check=True)
            assert out.read_text().splitlines()==[' '.join(map(str,z)) for z in ids]
        with ThreadPoolExecutor(workers)as pool:list(pool.map(job,jobs))
    if cross:
        from cover49 import domains
        from check52 import inherit
        from verify49 import supported
        from support50 import chart_directions
        import math
        mix={}
        with gzip.open(S50/'runs/mixed.multipliers.jsonl.gz','rt')as f:
            for w,proof in map(json.loads,f):
                if w in cross and cross[w][0]=='cross':mix[w]=old_shape(w,proof,False)
        if any(mode=='cross_extra' for mode,b in cross.values()):
            import lzma
            from verify_lp49 import certified
            with lzma.open(S49/'runs/support_all.jsonl.xz','rt')as f:
                for line in f:
                    if line[2:30] not in cross:continue
                    w,proof=json.loads(line)
                    if cross[w][0]=='cross_extra':mix[w]=certified(w,proof)
        assert set(mix)==set(cross)
        with TemporaryDirectory()as d:
            tmp=Path(d);binary=tmp/'cross'
            subprocess.run(['g++','-O3','-std=c++17',str(root/'replay_cross.cpp'),'-o',str(binary)],check=True)
            data=inherit()
            def four(w):
                mode,bounds=cross[w];t,m,ks,boxes=domains(w,*data,True,MODES[mode][2]);rev=(t,m)!=signature(w)
                cs=tmp/(w+'.lin');cuts4=supported(mix[w],rev)
                cs.write_text(''.join(' '.join(map(str,[*r,v]))+'\n' for r,v in sorted(cuts4.items())))
                rows=set()
                for obj,rhs in zip(chart_directions(),bounds):
                    if rhs<=min(obj)*65536:continue
                    weights=[0]*5
                    for i,k in enumerate(obj[::-1] if rev else obj):weights[i]-=k*65536;weights[i+1]+=k*65536
                    weights[0]+=rhs;weights[4]-=rhs;g=math.gcd(*weights)
                    rows.add(tuple(n//g for n in weights))
                Path(str(cs)+'.s').write_text(''.join(' '.join(map(str,r))+'\n' for r in sorted(rows)))
                f=tmp/(w+'.in');f.write_text(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n')
                for r in boxes:
                    o=tmp/(w+'.out');subprocess.run([binary,f,'58',o,'independent',*map(str,r),cs],check=True,stderr=subprocess.DEVNULL);assert o.read_text().split()==[w]
            with ThreadPoolExecutor(workers)as pool:list(pool.map(four,sorted(cross)))
        print('Replayed',len(cross),'four-dimensional exclusions.',flush=True)
    print('Replayed',totalnodes,'nodes.',flush=True);print(json.dumps({k:m[k] for k in ('lower','upper','gap','gain','remaining_canonical')}),flush=True)
def hi_lo(m):return tuple(m[k] for k in ('lower','upper','gap','remaining_canonical','canonical_exclusions','canonical_realizations'))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--workers',type=int,default=4);o=a.parse_args();verify(P,o.workers)
