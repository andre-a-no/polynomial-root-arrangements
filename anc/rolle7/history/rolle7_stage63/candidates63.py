"""Rank unresolved words by neighboring exclusions and list tried searches."""
from pathlib import Path
from collections import Counter,defaultdict
import argparse,gzip,csv
root=Path(__file__).resolve().parent

def words(name):
    with gzip.open(root/'results'/name,'rt') as f:return set(f.read().splitlines())

def neighbors(w):
    for i,(a,b) in enumerate(zip(w,w[1:])):
        if abs(int(a)-int(b))<=1:continue
        v=w[:i]+b+a+w[i+2:]
        yield min(v,v[::-1])

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--limit',type=int,default=80)
    args=parser.parse_args();base=words('unresolved_canonical.txt.gz');excluded=words('excluded_canonical.txt.gz')
    first=Counter(w for x in excluded for w in set(neighbors(x)) if w in base)
    second=Counter(w for x,c in first.items() for w in set(neighbors(x)) if w in base for _ in range(c))
    attempted=defaultdict(set)
    with gzip.open(root/'results/search_attempts.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['outcome']!='skipped':attempted[r['word']].add(r['search'])
    print('word\tneighbor_exclusions\tprior_searches')
    for w in sorted(base,key=lambda w:(-first[w],-second[w],len(attempted[w]),w))[:args.limit]:
        print(w,first[w],','.join(sorted(attempted[w])),sep='\t')
if __name__=='__main__':main()
