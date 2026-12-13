from shapes58 import *
from functools import lru_cache
@lru_cache(12000)
def finite(z,sg,mask):
    k=len(z)-1
    if k==7 and sg<0:return False
    if k<=4 or k==5 and sg>0:return True
    x=sp.symbols('x');p=sp.Poly.from_list(list(reversed(z)),gens=x)
    # A pinned original zero removes one common linear factor from the full pencil.
    for j in (0,1):
        if mask&(1<<j):
            if p.eval(j)!=0:return False
            p=p.exquo(sp.Poly(x-j,x))
    for f,m in p.sqf_list()[1]:
        if m>=3 or f.count_roots(-sp.oo,sp.oo)<f.degree():return True
    return False
def main():
    w=Path(__file__).resolve().parent.parent/'w58';tab=json.loads((w/'shapes.json').read_text());ans=[]
    for line in (w/'shape_data').read_text().splitlines():
        name,k,*rest=line.split();z,g=tab[name];flags=sum(1<<m for m in range(4) if finite(tuple(z),g,m));ans.append(' '.join([name,k,str(flags),*rest]))
    (w/'mixed.dat').write_text('\n'.join(ans)+'\n')
if __name__=='__main__':main()
