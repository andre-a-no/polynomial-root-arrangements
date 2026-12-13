"""Look for a finite-pencil certificate on the open stage-68 pairs."""
import argparse,json
from base68 import ROOT,lines,positives
from finite64 import signs,mask
from graph68 import replay

def first(w,poly,g,known,full):
    _,at=signs(poly);masks=mask(poly,g)
    if not masks:return
    free=range(0,57,2)
    for v in (w,w[::-1]):
        pinned=[[2*i+1 for i,c in enumerate(v) if at[j][int(c)]==(0,0)] for j in (0,1)]
        for left,right in (pinned,(pinned[0],free),(free,pinned[1])):
            for a in left:
                for b in right:
                    if a>=b:continue
                    slots=[a,b];bits=sum(1<<j for j,h in enumerate(slots) if h%2 and v[h//2]=='0')
                    if not masks&(1<<bits):continue
                    p=['finite2',list(poly),g,slots]
                    n=replay(v,p,known,full)
                    if n:return [p if v==w else ['reverse',p],n]
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('words',nargs='+')
    parser.add_argument('--coefficients',required=True,help='ascending integer coefficients in JSON')
    parser.add_argument('--sign',type=int,choices=(1,-1),default=1)
    args=parser.parse_args();poly=tuple(json.loads(args.coefficients))
    if not 2<=len(poly)<=8 or poly[-1]<=0 or not all(type(v)==int for v in poly):parser.error('invalid coefficients')
    rem=set(lines(ROOT/'results/unresolved_canonical.txt.gz'))
    if not set(args.words)<=rem:parser.error('unknown or noncanonical target')
    known=positives();full=rem|{w[::-1] for w in rem}
    for w in args.words:
        p=first(w,poly,args.sign,known,full)
        if p:print(json.dumps([w,*p]),flush=True)
if __name__=='__main__':main()
