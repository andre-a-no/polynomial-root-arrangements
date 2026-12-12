"""Look for an exclusion of a remaining word using certified direction templates."""
import argparse
import gzip
import json
from pathlib import Path
from base72 import ROOT,lines,positives
from verify72 import graph
from graphcontrol64 import adapt

def placements(word,program):
    """Enumerate eligible free and pinned two-anchor positions for one direction."""
    from itertools import combinations
    from generic59 import regular
    from finite64 import mask,signs
    typ,coeff,g,_=program
    if typ.endswith(('freefinite72','freedrop72')):
        yield from combinations(range(29),2)
        return
    if not typ.endswith(('_drop72','_pin72')):return
    drop=typ.endswith('_drop72')
    _,on=signs(tuple(coeff))
    bits=15 if drop else mask(tuple(coeff),g)
    def choices(j):
        return list(range(0,57,2))+[2*i+1 for i,c in enumerate(word) if on[j][int(c)]==(0,0)]
    for a in choices(0):
        for b in choices(1):
            if a>=b or not(a%2 or b%2):continue
            kinds=tuple(int(word[h//2]) if h%2 else -1 for h in (a,b))
            pinned_roots=sum(1<<j for j,d in enumerate(kinds) if d==0)
            if not bits&(1<<pinned_roots) or drop and not regular(kinds):continue
            yield a,b

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('words',nargs='+',help='canonical words from the current remainder')
    parser.add_argument('--output',type=Path,required=True,help='new .jsonl.gz file')
    parser.add_argument('--all-anchors',action='store_true',help='also try every eligible anchor pair for the saved directions')
    args=parser.parse_args()
    words=set(args.words)
    remaining=set(lines(ROOT/'results/unresolved_canonical.txt.gz'))
    if not words<=remaining:parser.error('Use canonical words from the stage-72 remainder')
    known=positives();full=remaining|{w[::-1] for w in remaining}
    templates=[]
    for wave in json.loads((ROOT/'results/graphs.json').read_text()):
        for source,(p,count) in wave.items():
            if p[0]=='reverse':source=source[::-1];p=p[1]
            templates.append((source,p))
    with gzip.open(args.output,'xt',encoding='utf-8') as out:
        for w in sorted(words):
            found=False
            for v in (w,w[::-1]):
                tried=set()
                for source,p in sorted(templates,key=lambda a:sum(x!=y for x,y in zip(a[0],v))):
                    name=p[0];initial=True
                    if name in ('pinned','drop71','finite2') or name.endswith(('_drop72','_pin72')):
                        anchors=adapt(v,source,'pinned',p[-1])
                        if anchors is None:
                            if not args.all_anchors:continue
                            initial=False;program=p
                        else:program=[*p[:-1],anchors]
                    else:program=p
                    trial=[program] if initial else []
                    if args.all_anchors and len(program)==4:
                        template_key=json.dumps(program[:-1])
                        if template_key not in tried:
                            tried.add(template_key)
                            trial.extend([*program[:-1],list(a)] for a in placements(v,program))
                    for proposal in trial:
                        key=json.dumps(proposal)
                        if key in tried:continue
                        tried.add(key)
                        count=graph(v,proposal,known,full)
                        if not count:continue
                        oriented=proposal if v==w else ['reverse',proposal]
                        print(json.dumps([w,oriented,count],separators=(',',':')),file=out,flush=True)
                        print(w,count,flush=True);found=True;break
                    if found:break
                if found:break

if __name__=='__main__':main()
