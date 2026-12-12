"""Combinatorial root deletion with the complete sextic word corpus.

Bounds follow p=(x-r)q and p^(j)=(x-r)q^(j)+j q^(j-1).
If no sextic word respects all forced comparisons, the parent is impossible.
"""
from .words import validate_word
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]

def deletion_bounds(w,k,n=7):
    pos=[[i for i,c in enumerate(w) if c==str(j)] for j in range(n)]
    r=pos[0][k];bounds=[[[x,x] for i,x in enumerate(pos[0]) if i!=k]]
    for j in range(1,n-1):
        bounds.append([[a,b] for a,b in zip(pos[j],pos[j][1:])]);m=n-1-j
        for x,c in enumerate(w):
            def signp(d):return 0 if int(c)==d else (-1)**sum(t>x for t in pos[d])
            if x==r:known=signp(j+1)
            else:
                prev=bounds[j-1]
                if any(a==b==x for a,b in prev):s=0
                elif any(a<x<b for a,b in prev):continue
                else:s=(-1)**sum(a>=x if a!=b else a>x for a,b in prev)
                t=signp(j)
                if t==0:known=-s
                elif s==0 or s*t<0:known=t
                else:continue
                known*=1 if x>r else -1
            if known not in (-1,1):raise ValueError('Expected strict known sign')
            left=sum(b<=x for a,b in bounds[j]);inside=[i for i,(a,b) in enumerate(bounds[j]) if a<x<b]
            if len(inside)>1:raise ValueError('Overlapping consecutive derivative intervals')
            if inside:
                i=inside[0]
                if known==(-1)**(m-left):bounds[j][i][0]=x
                else:bounds[j][i][1]=x
            elif known!=(-1)**(m-left):return None
    return bounds

class Checker:
    def __init__(self):
        self.words=sorted(json.loads((ROOT/'data/certificates_n6.json').read_text()))
        self.all=(1<<len(self.words))-1;self.masks=[[0]*21 for _ in range(21)]
        for k,w in enumerate(self.words):
            counts=[0]*6;order=[];offset=[0,6,11,15,18,20]
            for c in w:
                j=int(c);order.append(offset[j]+counts[j]);counts[j]+=1
            for i,a in enumerate(order):
                for b in order[i+1:]:self.masks[a][b]|=1<<k
    def compatible(self,bounds):
        flat=[p for row in bounds for p in row];bits=self.all
        for a,(lo,hi) in enumerate(flat):
            for b,(lo2,hi2) in enumerate(flat):
                if a!=b and hi<=lo2:
                    bits &= self.masks[a][b]
                    if not bits:return False
        return True
    def solve(self,w):
        for k in range(7):
            bounds=deletion_bounds(w,k)
            if bounds is None or not self.compatible(bounds):return k
        return None

def main():
    import gzip,time,argparse
    ap=argparse.ArgumentParser();ap.add_argument('--limit',type=int,default=1000);ap.add_argument('--stride',type=int,default=637);ap.add_argument('--start',type=int,default=0);a=ap.parse_args()
    solver=Checker();t=time.monotonic();found=[];processed=0
    with gzip.open(ROOT/'results/unresolved_canonical.txt.gz','rt') as f:
        for i,line in enumerate(f):
            if i<a.start or (i-a.start)%a.stride:continue
            w=line.strip();k=solver.solve(w);processed+=1
            if k is not None:found.append({'word':w,'root_index':k})
            if processed>=a.limit:break
            if processed%10000==0:print({'processed':processed,'excluded_pairs':len(found),'seconds':round(time.monotonic()-t,2)},flush=True)
    path=ROOT/'results/stage2'/f'deletion_order_{a.start}_{a.stride}.json'
    path.write_text(json.dumps(found,separators=(',',':'))+'\n')
    stats={'processed':processed,'excluded_pairs':len(found),'seconds':round(time.monotonic()-t,2),'start':a.start,'stride':a.stride}
    path.with_suffix('.stats.json').write_text(json.dumps(stats,indent=2)+'\n');print(stats,flush=True)

if __name__=='__main__':main()
