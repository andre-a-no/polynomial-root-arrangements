"""Verify direct integer-root proposals, retaining one exact polynomial per word."""
from pathlib import Path
import json
from prev_certify_new import bracket_certificate
from controls import verify
R=Path(__file__).resolve().parent
def run():
    base=set((R/'base.txt').read_text().splitlines());found={}
    candidates=[]
    for p in [R/'numeric/small.txt',R/'numeric/allhits.txt',*sorted((R/'numeric').glob('other*.txt'))]:
        if not p.exists():continue
        for line in p.read_text().splitlines():
            target,*xx=line.split();rr=list(map(int,xx));assert len(rr)==7 and rr==sorted(set(rr)) and rr[0]==0
            candidates.append((rr[-1],target,rr))
    for _,target,rr in sorted(candidates):
        if target in found:continue
        c=[1]
        for x in rr:c=[a-x*b for a,b in zip(c+[0],[0]+c)]
        res=bracket_certificate(c,rr[-1],40) or bracket_certificate(c,rr[-1],110)
        if res is None:continue
        actual,cert=res
        if actual==target and actual in base:
            assert cert.pop('coefficients')==c
            cert['roots']=rr;verify(actual,cert);found[actual]=cert
    (R/'results').mkdir(exist_ok=True)
    (R/'results/positive.jsonl').write_text(''.join(json.dumps({'word':w,'certificate':c},separators=(',',':'))+'\n' for w,c in sorted(found.items())))
    print('positive witnesses',[(w,c['roots']) for w,c in found.items()])
if __name__=='__main__':run()
