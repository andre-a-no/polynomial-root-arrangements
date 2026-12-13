"""Look for a reproducible exclusion for open stage-65 words."""
from base65 import ROOT,lines
from verify65 import check_one
from strong57 import verified
import argparse,json,sys
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('words',nargs='+')
    parser.add_argument('--method',choices=('rank','tangent','hull','rayleigh'),default='rank')
    parser.add_argument('--grid',choices=(256,512,1024,2048),type=int,default=1024)
    parser.add_argument('--depth',type=int,default=5);parser.add_argument('--rounds',type=int,default=6)
    parser.add_argument('--subrounds',type=int,default=3);a=parser.parse_args()
    ws=list(dict.fromkeys(a.words));rem=set(lines(ROOT/'results/unresolved_canonical.txt.gz'))
    if not set(ws)<=rem:parser.error('word outside the stage-65 canonical remainder')
    if min(a.depth,a.rounds,a.subrounds)<0:parser.error('negative budget')
    import rank62,tangent63,cornerhull65,rayleigh65
    methods={'rank':('R',rank62),'tangent':('T',tangent63),'hull':('hull65',cornerhull65),'rayleigh':('ray65',rayleigh65)}
    name,mod=methods[a.method];verified(set(ws))
    for w in ws:
        proof=mod.search(w,a.grid,a.depth,a.rounds,a.subrounds)
        if proof:
            case=[w,name,proof];assert check_one(case)>0;print(json.dumps(case,separators=(',',':')),flush=True)
        else:print(w,'budget exhausted',file=sys.stderr,flush=True)
if __name__=='__main__':main()
