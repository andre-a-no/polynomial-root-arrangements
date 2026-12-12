"""Find and verify individual certificates for specified open canonical words."""
import argparse
from contextlib import nullcontext
import gzip
import json
from pathlib import Path

from base71 import ROOT,lines
from strong57 import verified
from reflect64 import reflected
from verify71 import individual
import divided71
import product71
import rank62

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("words",nargs="+")
    parser.add_argument("--method",choices=("rank","product","divided"),default="product")
    parser.add_argument("--reverse",action="store_true")
    parser.add_argument("--depth",type=int,default=7)
    parser.add_argument("--rounds",type=int,default=7)
    parser.add_argument("--subrounds",type=int,default=3)
    parser.add_argument("--grid",type=int,choices=(1024,2048),default=2048)
    parser.add_argument("--output",type=Path,required=True,help="new .jsonl.gz file")
    args=parser.parse_args()
    words=list(dict.fromkeys(args.words))
    if not set(words)<=set(lines(ROOT/"results/unresolved_canonical.txt.gz")):
        parser.error("Use canonical words from this checkpoint's remaining list")
    if min(args.depth,args.rounds,args.subrounds)<0:
        parser.error("Search budgets must be nonnegative")
    verified(set(words))
    module={"product":product71,"rank":rank62,"divided":divided71}[args.method]
    with gzip.open(args.output,"xt",encoding="utf-8") as output:
        for w in words:
            with reflected(w) if args.reverse else nullcontext(w) as v:
                proof=module.search(v,args.grid,args.depth,args.rounds,args.subrounds)
            if not proof:continue
            if args.method in ("product","divided"):row=[w,module.__name__,[args.reverse,proof]]
            elif args.reverse:row=[w,"reverse67",["R",proof]]
            else:row=[w,"R",proof]
            raw=json.dumps(row,separators=(",",":"))
            _,count=individual(gzip.compress(raw.encode()))
            print(raw,file=output,flush=True)
            print(w,count,flush=True)

if __name__=="__main__":
    main()
