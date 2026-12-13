"""Look for an individual exclusion inside the stage-60 remainder."""
from base61 import dataset
from audit61 import check_one
from strong57 import verified
import argparse,json,sys

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('words',nargs='+')
    parser.add_argument('--method',choices=('moments','bernstein','vieta','ranks','means','areas','distances','boxes'),default='bernstein')
    parser.add_argument('--grid',type=int,choices=(256,512,1024,2048),default=1024)
    parser.add_argument('--depth',type=int,default=5)
    parser.add_argument('--rounds',type=int,default=6)
    parser.add_argument('--subrounds',type=int,default=4)
    parser.add_argument('--nodes',type=int,default=700)
    a=parser.parse_args();_,base=dataset();ws=list(dict.fromkeys(a.words))
    if not set(ws)<=base:parser.error('word outside stage-60 canonical remainder')
    if min(a.depth,a.rounds,a.subrounds,a.nodes)<0:parser.error('negative budget')
    verified(set(ws))
    for w in ws:
        proof=None
        if a.method=='moments':
            from grid60 import grid
            import marked57
            with grid(a.grid):tree=marked57.run(w,a.depth,a.rounds,a.subrounds)
            if tree:proof=('G',[a.grid,tree])
        elif a.method=='distances':
            from pair61 import seek
            proof=seek(w,a.grid,a.rounds,a.nodes)
        elif a.method=='boxes':
            from box61 import solve,binary
            proof=solve(w,a.rounds,a.nodes,binary()[1])
        else:
            import polar61,vieta61,slots61,mean61,area61
            m,module={'bernstein':('P',polar61),'vieta':('V',vieta61),'ranks':('T',slots61),'means':('A',mean61),'areas':('I',area61)}[a.method]
            tree=module.search(w,a.grid,a.depth,a.rounds,a.subrounds)
            if tree:proof=(m,tree)
        if proof:
            record=[w,*proof];assert check_one(record)>0
            print(json.dumps(record,separators=(',',':')),flush=True)
        else:print(w,'budget exhausted',file=sys.stderr,flush=True)
if __name__=='__main__':main()
