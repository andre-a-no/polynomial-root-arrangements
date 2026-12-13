"""Look for new individual exclusions for specific remaining canonical words."""
import argparse
import gzip
import json
from pathlib import Path
from base69 import ROOT, lines
from strong57 import verified
from verify67 import check_one
from reflect64 import reflected
import rank62
import support66

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("words", nargs="+")
    parser.add_argument("--method", choices=("rank","support"), default="rank")
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--subrounds", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True, help="new .jsonl.gz output")
    args = parser.parse_args()
    words = list(dict.fromkeys(args.words))
    remaining = set(lines(ROOT / "results/unresolved_canonical.txt.gz"))
    if not set(words) <= remaining or min(args.depth,args.rounds,args.subrounds) < 0:
        parser.error("Use remaining canonical words and nonnegative budgets")
    method, module = ("R",rank62) if args.method=="rank" else ("support66",support66)
    verified(set(words))
    with gzip.open(args.output,"xt",encoding="utf-8") as output:
        for w in words:
            budgets = (1024,args.depth,args.rounds,args.subrounds)
            if args.reverse:
                with reflected(w) as v:
                    proof = module.search(v,*budgets)
                row = [w,"reverse67",[method,proof]]
            else:
                proof = module.search(w,*budgets)
                row = [w,method,proof]
            if proof:
                count = check_one(row)
                assert count > 0
                print(json.dumps(row,separators=(",",":")),file=output,flush=True)
                print(w,count,flush=True)
if __name__ == "__main__":
    main()
