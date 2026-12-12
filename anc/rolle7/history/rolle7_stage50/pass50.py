from base50 import *
from critical_cuts import run
from collections import Counter
import csv
def main():
    mode=sys.argv[1];ws=base();inh,bounds=inputs()
    if mode=='mirror':
        old=set(gzip.decompress((OLD/'runs/average.targets.gz').read_bytes()).decode().split())
        rows=[w for w in ws if w not in old]
        rev=True;depth=56;budget=2000;workers=6
    else:
        u={r['tail'] for r in csv.DictReader((OLD/'results/derivative_families.tsv').open(),delimiter='\t') if r['status49']=='unresolved'}
        rows=[w for w in ws if signature(w)[0] in u];rev=True;depth=59;budget=4500;workers=4
    (P/(mode+'.targets')).write_text(''.join(w+'\n' for w in sorted(rows)))
    found=run(rows,*inh,bounds,P/mode,P/('seek_'+mode),depth,budget,workers,rev,batch_size=(6 if mode=='mirror' else 1))
    run(rows,*inh,bounds,P/(mode+'_checked'),P/'check',depth,0,workers,rev,set(found),batch_size=(6 if mode=='mirror' else 1))
if __name__=='__main__':main()
