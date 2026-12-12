"""Search any listed canonical word with a selected interval method, then verify every hit."""
from base60 import dataset
from audit60 import check_one
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,json,subprocess,sys

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('words',nargs='+',help='canonical words')
    parser.add_argument('--method',choices=['moments','coordinates','distances','combined'],default='moments')
    parser.add_argument('--grid',type=int,choices=[128,256,512,1024,2048],default=128,help='bracket denominator for the moments method')
    parser.add_argument('--depth',type=int,default=3)
    parser.add_argument('--rounds',type=int,default=6)
    parser.add_argument('--subrounds',type=int,default=4)
    parser.add_argument('--nodes',type=int,default=3000)
    args=parser.parse_args()
    words=list(dict.fromkeys(args.words))
    _,parent=dataset()
    if any(w not in parent for w in words):parser.error('word outside the stage-59 canonical remainder')
    if min(args.depth,args.rounds,args.subrounds,args.nodes)<0:parser.error('budgets must be nonnegative')
    from strong57 import verified
    from moments60 import enhanced
    from marked57 import run
    import implicit57,fused57,base57
    verified(set(words));method=dict(moments='n',coordinates='m',distances='i',combined='y')[args.method]
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        if args.grid!=128 and method!='n':parser.error('the grid option applies to moments')
        if method=='n' and args.grid!=128:method='G'
        if method in ('i','y'):
            subprocess.run(['g++','-O3','-std=c++17',base57.ROOT/'distance57.cpp','-o',folder/'distance'],check=True)
            implicit57.WORK=fused57.WORK=folder
        for w in words:
            if method=='G':
                from grid60 import grid
                with grid(args.grid):raw=run(w,args.depth,args.rounds,args.subrounds)
                proof=[args.grid,raw] if raw else None
            elif method=='n':
                with enhanced():proof=run(w,args.depth,args.rounds,args.subrounds)
            elif method=='m':proof=run(w,args.depth,args.rounds,args.subrounds)
            elif method=='i':proof=implicit57.run(w,args.nodes,folder)
            else:proof=fused57.seek(w,args.rounds,args.nodes,folder)
            if proof:
                record=[w,method,proof];checks=check_one(record);assert checks>0
                print(json.dumps(record,separators=(',',':')),flush=True)
            else:print(w,'no certificate within budget',file=sys.stderr,flush=True)
if __name__=='__main__':main()
