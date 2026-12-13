"""Turn numerical proposals into integer polynomials and prove their full root words."""
from fractions import Fraction
from functools import reduce
from math import gcd
from pathlib import Path
import argparse,gzip,json
from controls import verify
ROOT=Path(__file__).resolve().parent

def coefficients(roots,threshold):
    # y=D*x. Divide the primitive by 420 D^7 to recover the normalized height.
    q=[1]
    for x in roots:q=[a-x*b for a,b in zip(q+[0],[0]+q)]
    t=Fraction(threshold);D=roots[-1]
    p=[c*(420//(7-i))*t.denominator for i,c in enumerate(q)]
    p.append(-420*t.numerator*D**7)
    div=reduce(gcd,p);return [a//div for a in p]

def bracket_certificate(p,scale,precision=32):
    # Integer ordinates on the grid y=n/2^precision. Each root interval
    # is proved by opposite signs, independently of numerical abscissae.
    den=1<<precision; bound=3*scale*den
    derivatives=[p]
    for d in range(6):
        prev=derivatives[-1]
        derivatives.append([(len(prev)-1-i)*c for i,c in enumerate(prev[:-1])])
    higher=[];allroots=[]
    for d in range(6,-1,-1):
        scaled=[a*den**i for i,a in enumerate(derivatives[d])]
        def eval_at(x):
            y=0
            for c in scaled:y=y*x+c
            return y
        roots=[]
        for a,b in zip([-bound]+[r[1] for r in higher],[r[0] for r in higher]+[bound]):
            if b<=a:return None
            left,right=eval_at(a),eval_at(b)
            if left*right>=0:return None
            while b-a>2:
                m=(a+b)//2;y=eval_at(m)
                if y==0:
                    a,b=m-1,m+1
                    if eval_at(a)*eval_at(b)>=0:return None
                    break
                if (y<0)==(left<0):a=m
                else:b=m
            roots.append((a,b));allroots.append((a,b,d))
        higher=roots
    allroots.sort()
    if any(x[1]>=y[0] for x,y in zip(allroots,allroots[1:])):return None
    w=''.join(str(d) for a,b,d in allroots)
    limits=[allroots[0][0]-1]+[(a[1]+b[0])//2 for a,b in zip(allroots,allroots[1:])]+[allroots[-1][1]+1]
    if w>w[::-1]:
        w=w[::-1];p=[v*(-1)**i for i,v in enumerate(p)];limits=[-v for v in reversed(limits)]
    cert={'coefficients':p,'denominator':den,'boundaries':limits};verify(w,cert)
    return w,cert

def certify(paths):
    baseline=set(gzip.open(ROOT/'inputs/stage44.txt.gz','rt').read().splitlines())
    with gzip.open(ROOT/'inputs/witnesses.jsonl.gz','rt') as f:
        known={json.loads(line)['word'] for line in f}
    (ROOT/'output').mkdir(exist_ok=True)
    certs={};seeds=set();attempts=0;bad=0;claimed=set();other={}
    for path in paths:
        raw=gzip.decompress(path.read_bytes()).decode() if path.suffix=='.gz' else path.read_text()
        for line in raw.splitlines():
            target,*rs,level=line.split();rs=list(map(int,rs));attempts+=1;claimed.add(target)
            assert target in baseline and len(rs)==6 and rs[0]==0 and all(a<b for a,b in zip(rs,rs[1:]))
            p=coefficients(rs,level)
            r=bracket_certificate(p,rs[-1])
            if not r:r=bracket_certificate(p,rs[-1],96)
            if not r:bad+=1;continue
            word,proof=r
            if word!=target:other[word]=other.get(word,0)+1
            if word in baseline:
                assert word not in known
                certs.setdefault(word,proof);seeds.add(tuple(rs[1:-1]))
    (ROOT/'output/new_witnesses.jsonl').write_text(''.join(json.dumps({'word':w,'certificate':c},separators=(',',':'))+'\n' for w,c in sorted(certs.items())))
    (ROOT/'output/positive_seeds.txt').write_text(''.join(' '.join(map(str,s))+'\n' for s in sorted(seeds)))
    stats={'proposals':attempts,'distinct_proposed':len(claimed),'certified_new_canonical':len(certs),'exact_search_failed':bad,'exact_word_different':sum(other.values()),'proposal_files':[p.name.removesuffix('.gz') for p in paths]}
    (ROOT/'output/positive_run.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('paths',nargs='*',type=Path);args=p.parse_args()
    if args.paths:certify(args.paths)
    else:
        saved=ROOT/'results'
        original=json.loads((saved/'positive_run.json').read_text())
        certify([saved/'proposals'/(name+'.gz') for name in original['proposal_files']])
        assert json.loads((ROOT/'output/positive_run.json').read_text())==original
        assert (ROOT/'output/new_witnesses.jsonl').read_bytes()==gzip.decompress((saved/'new_witnesses.jsonl.gz').read_bytes())
