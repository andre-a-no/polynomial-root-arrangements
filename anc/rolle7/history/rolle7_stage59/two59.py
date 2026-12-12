from pathlib import Path
from itertools import chain
import json

def make(source,dest):
    import sys
    sys.path.insert(0,str(source))
    from shapes58 import polynomials,records,exact
    cats={};seen=set()
    with (dest/'two.dat').open('w') as out:
        for poly in polynomials():
            k=len(poly)-1;bounded=exact(poly)
            for g in (-1,1):
                mode=1 if k==7 and g<0 else 0 if bounded or k<=4 or k==5 and g>0 else 2
                vs=records(poly,g);cells=vs[:42]
                for i in range(42,len(vs),2):cells.extend([vs[i+1],vs[i+1]])
                key=(k,mode,*cells)
                if key in seen:continue
                seen.add(key);name=f'H{len(cats)}';cats[name]=[list(poly),g,mode]
                print(name,k,2,mode,*cells,file=out)
    (dest/'two.json').write_text(json.dumps(cats))
if __name__=='__main__':
    import sys
    make(*map(Path,sys.argv[1:]))
