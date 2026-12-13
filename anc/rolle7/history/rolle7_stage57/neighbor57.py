"""Start the degree-seven fitter at the nearest previously witnessed words."""
from base57 import *
from path57 import positives
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
from prev_certify_new import bracket_certificate
from controls import verify
import numpy as np,subprocess,io
def records():
    from base56 import S49
    with zipfile.ZipFile(S49/'stage48.zip')as original:
        z=original
        for n in range(48,44,-1):
            prefix=f'rolle7_stage{n}/'
            if n>45:rows=z.read(prefix+'results/positive.jsonl').splitlines()
            else:rows=sum((gzip.decompress(z.read(prefix+f)).splitlines() for f in ('inputs/witnesses.jsonl.gz','results/new_witnesses.jsonl.gz')),[])
            for row in rows:
                a=json.loads(row);yield a['word'],a['certificate']
            if n>45:z=zipfile.ZipFile(io.BytesIO(z.read(prefix+f'stage{n-1}.zip')))
def features(w):return [j for d in '0123456' for j,c in enumerate(w) if d==c]
def seed(w,c):
    if 'roots' in c:a=c['roots']
    else:
        coeff=c['coefficients'];q=c['denominator'];bb=c['boundaries']
        from controls import evaluate
        a=[]
        for i,k in enumerate(w):
            if k!='0':continue
            l,r=bb[i:i+2];left=evaluate(coeff,l,q)>0
            for _ in range(28):
                m=(l+r)//2
                if m==l:break
                if (evaluate(coeff,m,q)>0)==left:l=m
                else:r=m
            a.append((l+r)/2)
    return [(v-a[0])/(a[-1]-a[0]) for v in a]
def main():
    d=WORK/'neighbor';d.mkdir(exist_ok=True);data=dict(records());known=sorted(positives());ws=pending()
    t=cKDTree(np.array([features(w) for w in known],float));_,I=t.query(np.array([features(w) for w in ws],float),k=10,p=1)
    rng=np.random.default_rng(57121);starts=[];cache={}
    for w,idx in zip(ws,I):
        seen=set()
        for j in idx:
            s=known[j];orig=min(s,s[::-1])
            if orig not in cache:cache[orig]=seed(orig,data[orig])
            roots=cache[orig] if s==orig else [1-u for u in reversed(cache[orig])]
            if min(np.diff(roots))<=1e-14 or tuple(roots) in seen:continue
            seen.add(tuple(roots));starts.append(' '.join(map(str,[w,*roots])))
    rng.shuffle(starts);binary=d/'seek';subprocess.run(['g++','-O3','-std=c++17',PARENT/'positive56.cpp','-o',binary],check=True)
    workers=int(sys.argv[1])
    def local(i):
        inp=d/f'{i}.in';out=d/f'{i}.candidates';inp.write_text('\n'.join(starts[i::workers])+'\n');subprocess.run([binary,inp,out],check=True);return out.read_text().splitlines()
    with ThreadPoolExecutor(workers)as pool:results=sum(pool.map(local,range(workers)),[])
    cert={}
    for row in results:
        w,*z=row.split();r=list(map(int,z));c=[1]
        for x in r:c=[a-x*b for a,b in zip(c+[0],[0]+c)]
        hit=bracket_certificate(c,max(r),80)
        if hit and hit[0]==w:verify(*hit);cert[w]=hit[1]
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'starts':len(starts),'raw':len(results),'witnesses':cert}))
if __name__=='__main__':main()
