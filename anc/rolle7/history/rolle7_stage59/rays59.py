from pathlib import Path
from math import comb
import sys
def make(parent,out):
    sys.path.insert(0,str(parent))
    from shapes58 import polynomials
    polys=[(1,),*polynomials()]
    lines=[]
    for z in polys:
        a=list(z)+[0]*(8-len(z))
        b=[sum(comb(j,d)*a[j] for j in range(d,8)) for d in range(8)]
        lines.append(' '.join(map(str,a+b)))
    out.write_text('\n'.join(lines)+'\n')
    print(len(lines))
if __name__=='__main__':make(*map(Path,sys.argv[1:]))
