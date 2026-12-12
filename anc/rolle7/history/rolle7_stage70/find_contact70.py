"""Generate and independently replay one interval certificate for a boundary of a word."""
import argparse
import gzip
import json
from pathlib import Path
from base70 import ROOT,lines
from strong57 import verified
import contact70

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('word')
    parser.add_argument('left',type=int,help='zero-based index of the left marker')
    parser.add_argument('right',type=int,help='zero-based index of the right marker')
    parser.add_argument('--anchor',action='store_true',help='use the exact fixed value for a marker of order 5 or 6')
    parser.add_argument('--depth',type=int,default=2)
    parser.add_argument('--rounds',type=int,default=4)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    w,i,j=args.word,args.left,args.right
    if w not in set(lines(ROOT/'results/unresolved_canonical.txt.gz')):
        parser.error('Choose an unresolved canonical word')
    if not (0<=i<j<28 and (j==i+1 and abs(int(w[i])-int(w[j]))>=2 or j==i+2 and w[i:j+1]=='010')):
        parser.error('Choose an adjacent transposition or a consecutive 010 triple')
    if args.rounds<1 or args.depth<0:
        parser.error('Use positive rounds and nonnegative depth')
    verified({w})
    if args.anchor:
        if j!=i+1 or not any(c in "56" for c in w[i:j+1]):
            parser.error('An anchor certificate requires a fixed marker of order 5 or 6')
        proof=contact70.anchor_search(w,i,j)
    else:
        proof=contact70.search(w,i,j,1024,args.depth,args.rounds,2)
    if proof:
        steps=contact70.replay(w,i,j,proof)
        assert steps>0
        with gzip.open(args.output,'xt',encoding='utf-8') as out:
            print(json.dumps([w,i,j,proof],separators=(',',':')),file=out)
        print(steps)
    else:
        print('No certificate within the selected search budget.')

if __name__=='__main__':
    main()
