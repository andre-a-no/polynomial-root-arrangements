"""Find new exclusions with a specified polynomial direction on the current remainder."""
from base67 import ROOT,lines,positives
from verify67 import replay_graph
from finite64 import signs,mask
import argparse,json
def first(w,poly,g,known,full):
    _,at=signs(poly);masks=mask(poly,g)
    if not masks:return
    free=set(range(0,57,2))
    for v in (w,w[::-1]):
        pinned=[{2*i+1 for i,c in enumerate(v) if at[j][int(c)]==(0,0)} for j in (0,1)]
        for sets in [pinned,(pinned[0],free),(free,pinned[1])]:
            for a in sorted(sets[0]):
                for b in sorted(sets[1]):
                    if a>=b:continue
                    slots=[a,b];root_bits=sum(1<<j for j,h in enumerate(slots) if h%2 and v[h//2]=='0')
                    if not masks&(1<<root_bits):continue
                    p=['finite2',list(poly),g,slots];n=replay_graph(v,p,known,full)
                    if n:return [p if v==w else ['reverse',p],n]
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('words',nargs='*')
    parser.add_argument('--coefficients',default='[0,0,0,0,0,14,-21,8]',help='ascending integer coefficients as a JSON list')
    parser.add_argument('--sign',type=int,choices=[1,-1],default=1);args=parser.parse_args()
    poly=tuple(json.loads(args.coefficients))
    if not 2<=len(poly)<=8 or not all(type(c)==int for c in poly) or poly[-1]<=0:parser.error('invalid direction')
    rem=set(lines(ROOT/'results/unresolved_canonical.txt.gz'));ws=args.words or sorted(rem)
    if not set(ws)<=rem:parser.error('word outside the canonical remainder')
    known=positives();full=rem|{w[::-1] for w in rem}
    for w in ws:
        proof=first(w,poly,args.sign,known,full)
        if proof:print(json.dumps([w,*proof],separators=(',',':')),flush=True)
if __name__=='__main__':main()
