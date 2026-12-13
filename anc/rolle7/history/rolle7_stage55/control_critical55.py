"""Both arithmetic implementations must retain exactly isolated known realizations."""
from base55 import *
from random import Random
from fractions import Fraction as F
import sympy as sp,math,subprocess
CPP=r'''
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#include "implicit55.hpp"
int main(){
    std::array<int,15> l,h;std::array<int,5> anchor;int q,p,count=0;
    while(std::cin>>q>>p){
        for(int& i:l)std::cin>>i;for(int& i:h)std::cin>>i;for(int& i:anchor)std::cin>>i;
        for(int pad:{0,25,1200}){
            auto a=l,b=h;for(int j=0;j<15;j++){if(j==anchor.front()||j==anchor.back())continue;a[j]-=pad;b[j]+=pad;}
            Oracle55 oracle(a,b,q,p,anchor);
            if(oracle.solve(oracle.initialL,oracle.initialH,nullptr,nullptr,2))return 1;
            count++;
        }
    }
    std::cout<<count;
}
'''
def run():
    x=sp.symbols('x');rng=Random(55071);items=[]
    while len(items)<32:
        roots=rng.sample(range(500),7);poly=sp.Poly(sp.prod(x-i for i in roots),x);points=[]
        for d in range(7):
            points.extend((F(a),F(b),d) for (a,b),m in poly.intervals(eps=sp.Rational(1,10**18)));poly=poly.diff()
        points.sort()
        if any(a[1]>=b[0] for a,b in zip(points,points[1:])):continue
        for seq in (points,[(-b,-a,d) for a,b,d in reversed(points)]):
            w=''.join(str(d) for a,b,d in seq);ids=[i for i,c in enumerate(w) if int(c)>=2];anc=[j for j,i in enumerate(ids) if w[i]=='2']
            def mask(d):return sum(2**j for j,i in enumerate(ids) if w[i+1:].count(d)%2==0)
            s=seq[ids[anc[0]]][:2];e=seq[ids[anc[-1]]][:2];ll=[];hh=[]
            for j,i in enumerate(ids):
                if j==anc[0]:l=h=0
                elif j==anc[-1]:l=h=65536
                else:
                    vals=[65536*(u-a)/(b-a) for u in seq[i][:2] for a in s for b in e];l,h=math.floor(min(vals)),math.ceil(max(vals))
                ll.append(l);hh.append(h)
            items.append(' '.join(map(str,[mask('1'),mask('0'),*ll,*hh,*anc])))
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder);source=root/'test.cpp';source.write_text(CPP);total=0
        for flags in ([],['-DVERIFY55']):
            exe=root/'audit';subprocess.run(['g++','-O3','-std=c++17','-I',P,*flags,source,'-o',exe],check=True)
            out=subprocess.run([exe],input='\n'.join(items)+'\n',text=True,capture_output=True,check=True)
            assert int(out.stdout)==3*len(items);total+=int(out.stdout)
    print(json.dumps({'integer_polynomials':len(items)//2,'orientations':2,'widths':3,'programs':2,'critical_level_checks':total}))
if __name__=='__main__':run()
