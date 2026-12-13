"""Rebuild and verify the lower-bound evidence from the source archives."""
import argparse,gzip,hashlib,json,re,zipfile
from pathlib import Path
from prev_restore44 import compressed

def evaluate(c,x,q):
    # c stores coefficients in descending order; scale by q**degree.
    z=c[0]
    for i,b in enumerate(c[1:],1): z=z*x+b*q**i
    return z

def verify(w,rec):
    q,v=rec['denominator'],rec['boundaries']
    assert type(q) is int and q>0 and len(v)==29 and all(type(x) is int for x in v) and all(a<b for a,b in zip(v,v[1:]))
    if 'roots' in rec:
        r=rec['roots'];assert len(r)==7 and all(type(x) is int for x in r) and all(a<b for a,b in zip(r,r[1:]))
        c=[1]
        for x in r:
            c=[a-x*b for a,b in zip(c+[0],[0]+c)]
    else:c=rec['coefficients']
    assert len(c)==8 and c[0] and all(type(x) is int for x in c)
    assert w<w[::-1] and [w.count(str(d)) for d in range(7)]==list(range(7,0,-1))
    for d in range(7):
        for i,k in enumerate(w):
            if k==str(d):assert evaluate(c,v[i],q)*evaluate(c,v[i+1],q)<0
        c=[(len(c)-1-i)*a for i,a in enumerate(c[:-1])]

def make(base,delta,out):
    allwords=set();records=[];hashes={}
    for path in (base,delta):
        with zipfile.ZipFile(path) as a:
            for n in sorted(a.namelist()):
                if not re.fullmatch(r'rolle7_experiment/results/(certificates_n7.jsonl.gz|stage\d+/certificates_n7_new.jsonl.gz)',n):continue
                raw=a.read(n); hashes[n]=hashlib.sha256(raw).hexdigest()
                for line in gzip.decompress(raw).splitlines():
                    row=json.loads(line);word=row['word']
                    assert word not in allwords
                    verify(word,row['certificate']);allwords.add(word);records.append(line)
    assert len(allwords)==52361
    out.mkdir(exist_ok=True,parents=True)
    (out/'witnesses.jsonl.gz').write_bytes(gzip.compress(b'\n'.join(sorted(records))+b'\n',mtime=0))
    (out/'known.txt.gz').write_bytes(compressed(sorted(allwords)))
    (out/'witness_sources.json').write_text(json.dumps(hashes,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('paths',nargs=3,type=Path);args=p.parse_args()
    make(*args.paths); print('Verified 52,361 canonical rational witnesses.')
