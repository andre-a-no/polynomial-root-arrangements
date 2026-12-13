"""Reconstruct the proposed integer polynomials and prove their strict root order."""
import gzip,json,zipfile
from pathlib import Path
from prev_certify_new import coefficients,bracket_certificate
from controls import verify
R=Path(__file__).resolve().parent
def certify(root=R):
    if (root/'baseline.txt').exists():base=set((root/'baseline.txt').read_text().splitlines())
    else:
        with zipfile.ZipFile(root/'stage45.zip') as archive:
            base=set(gzip.decompress(archive.read('rolle7_stage45/results/unresolved_canonical.txt.gz')).decode().splitlines())
    seen={};results=[]
    p=root/'numeric'
    for f in sorted([*p.glob('prop*.txt'),*p.glob('near*.out'),*p.glob('adv*.out')]):
        for row in f.read_text().splitlines():
            w,*args=row.split()
            assert w in base
            if f.name.startswith('prop'):
                rr=list(map(int,args[:6]));poly=coefficients(rr,args[-1]);scale=rr[-1]
            else:
                rr=list(map(int,args));assert len(rr)==7 and rr==sorted(set(rr)) and rr[0]==0
                poly=[1]
                for x in rr:poly=[a-x*b for a,b in zip(poly+[0],[0]+poly)]
                scale=rr[-1]
            proof=bracket_certificate(poly,scale,40) or bracket_certificate(poly,scale,120)
            actual=None if proof is None else proof[0]
            results.append((f.name,w,actual))
            if actual in base:
                verify(actual,proof[1]);seen.setdefault(actual,proof[1])
    simple=p/'simplified.txt'
    if simple.exists():
        for row in simple.read_text().splitlines():
            target,*values=row.split();rr=list(map(int,values))
            assert target in seen and rr==sorted(set(rr)) and len(rr)==7
            c=[1]
            for x in rr:c=[a-x*b for a,b in zip(c+[0],[0]+c)]
            actual,rec=bracket_certificate(c,rr[-1],40)
            assert actual==target and rec.pop('coefficients')==c
            rec['roots']=rr;verify(target,rec);seen[target]=rec
    return seen,results
if __name__=='__main__':
    seen,logs=certify()
    (R/'results/positive.jsonl').write_text(''.join(json.dumps({'word':w,'certificate':v},separators=(',',':'))+'\n' for w,v in sorted(seen.items())))
    (R/'results/proposals.json').write_text(json.dumps(logs,indent=2)+'\n')
    print(len(logs),'proposals',len(seen),'new canonical realizations',sum(w!=a for _,w,a in logs),'require relabeling',flush=True)
