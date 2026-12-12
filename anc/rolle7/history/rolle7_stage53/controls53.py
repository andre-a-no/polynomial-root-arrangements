"""Check all new contractors on rationally isolated, genuinely realizable words, in both orientations."""
from base53 import *
from verify53 import full_rows
from fractions import Fraction
from random import Random
from tempfile import TemporaryDirectory
import math,subprocess,sympy as sp
DRIVER=r"""
#include <algorithm>
#include <array>
#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <stdexcept>
#ifdef AUDIT
#include "audit.hpp"
#include "check_secular.hpp"
#include "check_fiber.hpp"
#else
#include "contract.hpp"
#include "secular.hpp"
#include "fiber.hpp"
#endif
int main(int argc,char**argv){
    loadFull(argv[1]);std::ifstream f(argv[2]);All l0,h0;
    for(int& v:l0)f>>v;for(int&v:h0)f>>v;
    std::string w=argv[3];int count=0,pad;
    while(f>>pad){
        std::array<int,21> l,h;std::array<int,6> ql,qh;int j=0,k=0;All a,b;
        for(int i=0;i<28;i++)if(w[i]!='0'){
            l[j]=std::max(0,l0[i]-pad);h[j]=std::min(65536,h0[i]+pad);
            if(w[i]=='1'){
                if(k==0||k==5)h[j]=l[j]=65536*(k==5);
                ql[k]=l[j];qh[k++]=h[j];
            }
            j++;
        }
        if(!narrow(l,h,a,b))return 2;
#ifdef AUDIT
        if(!secularAudit(l,h,a,b)||!fiberAudit(a,b)||!secularAudit(l,h,a,b)||levelImpossible(ql,qh,a,b))return 3;
#else
        if(!secularDiscovery(l,h,a,b)||!fiberContract(a,b)||!secularDiscovery(l,h,a,b)||levelImpossible<__int128_t>(ql,qh,a,b))return 3;
#endif
        for(int i=0;i<28;i++)if(a[i]>l0[i]||b[i]<h0[i])return 4;
        count++;
    }
    return count==3?0:5;
}
"""
def run():
    x=sp.symbols('x');rng=Random(537219);n=0
    with TemporaryDirectory()as d:
        tmp=Path(d);src=tmp/'control.cpp';src.write_text(DRIVER);bins=[]
        for tag in ['search','audit']:
            e=tmp/tag
            subprocess.run(['g++','-O2','-std=c++17','-I',P,*(['-DAUDIT'] if tag=='audit' else []),src,'-o',e],check=True);bins.append(e)
        while n<16:
            roots=sorted(rng.sample(range(0,350),7));poly=sp.Poly.from_list([1],x)
            for root in roots:poly*=sp.Poly(x-root,x)
            markers=[]
            for j in range(7):
                for ((a,b),m) in poly.intervals(eps=sp.Rational(1,10**18)):
                    assert m==1;markers.append((Fraction(a),Fraction(b),j))
                poly=poly.diff()
            markers.sort()
            if any(a[1]>=b[0] for a,b in zip(markers,markers[1:])):continue
            for rev in (0,1):
                m=[(-b,-a,j) for a,b,j in markers[::-1]] if rev else markers
                w=''.join(str(j) for a,b,j in m);q=[(a,b) for a,b,j in m if j==1];lo=[];hi=[]
                for a,b,j in m:
                    if (a,b)==q[0]:lo.append(0);hi.append(0);continue
                    if (a,b)==q[-1]:lo.append(65536);hi.append(65536);continue
                    r=[65536*(v-u)/(z-t) for v in (a,b) for u in q[0] for z in q[-1] for t in q[0]]
                    lo.append(math.floor(min(r)));hi.append(math.ceil(max(r)))
                # Regional constraints from the inherited catalog are only defined for its earlier open words.
                from support50 import full_rows as universal
                A,E=universal(w);(tmp/'r.x').write_text(full_rows(w,False,A,E))
                (tmp/'points').write_text(' '.join(map(str,lo+hi+[0,17,1000])))
                for e in bins:subprocess.run([e,tmp/'r',tmp/'points',w],check=True)
            n+=1
    print(json.dumps({'integer_polynomials':n,'orientations':2,'box_widths':3,'independent_programs':2,'checks':n*12}))
if __name__=='__main__':run()
