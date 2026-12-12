"""Known strictly realizable arrangements, isolated over the rationals."""
from base54 import *
from verify54 import spacing_system
from fractions import Fraction as F
from random import Random
from tempfile import TemporaryDirectory
import itertools,math,subprocess,sympy as sp,numpy as np
TEST=r"""
#include <algorithm>
#include <array>
#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <cstdint>
using All=std::array<int,28>;
constexpr int SC54=65536;
#define SCALE54 65536
std::vector<std::array<int,4>> controlRows;
auto* activeRows=&controlRows;
#ifdef AUDIT
#include "check_dbm54.hpp"
#else
#include "dbm54.hpp"
#endif
#ifdef AUDIT
std::string arrangement;
#include "check_levels54.hpp"
#include "check_backclip.hpp"
#else
std::string fullWord;
#include "levels54.hpp"
#include "backclip.hpp"
#endif
int main(int argc,char** argv){
    std::string w=argv[1];
#ifdef AUDIT
    arrangement=w;
#else
    fullWord=w;
#endif
    readZones(argv[2],w);
    std::ifstream in(argv[3]);All L,H;for(auto& x:L)in>>x;for(auto& x:H)in>>x;
    int lower[5][5]{},upper[5][5]{};
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)in>>lower[i][j]>>upper[i][j];
    int nc;in>>nc;for(int n=0;n<nc;n++){std::array<int,4> row;for(int& x:row)in>>x;controlRows.push_back(row);}
    if(!in)return 7;
    for(int pad:{0,25,1200}){
        Poly54 db;
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
            db.u[i][j]=std::min(db.u[i][j],upper[i][j]+pad);
            db.u[j][i]=std::min(db.u[j][i],-lower[i][j]+pad);
        }
        if(!db.reduce())return 8;
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)
            if(db.u[i][j]<upper[i][j]||-db.u[j][i]>lower[i][j])return 9;
        All l=L,h=H;
        std::array<int,5> a,b;
        int n=0;
        for(int i=0;i<28;i++){
            bool fixed=w[i]=='2'&&(n==0||n==4);
            if(!fixed){l[i]-=pad;h[i]+=pad;}
            if(w[i]=='2'){a[n]=l[i];b[n++]=h[i];}
        }
        if(!zoneClip(a,b))return 2;
        n=0;for(int i=0;i<28;i++)if(w[i]=='2'){
            if(a[n]>L[i]||b[n]<H[i])return 3;n++;
        }
#ifndef AUDIT
        Evidence54 evidence;if(levelCut(l,h,evidence))return 4;
#else
        auto sign=[&](int i,char d){return w[i]==d?0:std::count(w.begin()+i,w.end(),d)%2?-1:1;};
        std::vector<std::pair<int,int>> hi,lo;
        for(int i=0;i<28;i++)for(int j=i;j<28;j++){
            if(i!=j&&sign(i,'0')==sign(j,'0')&&sign(i,'0'))continue;
            int k=i==j?sign(i,'1'):sign(j,'0')-sign(i,'0');
            if(k>=0)hi.push_back({i,j});if(k<=0)lo.push_back({i,j});
        }
        for(int v=0;v<32;v++){
            auto a=lo[(31*v+1)%lo.size()],b=hi[(11*v+3)%hi.size()];
            auto c=lo[(7*v+5)%lo.size()],d=hi[(17*v+9)%hi.size()];
            if(auditLevel(l,h,{a.first,a.second,b.first,b.second,c.first,c.second,d.first,d.second,1+v%3}))return 5;
        }
#endif
    }
}
"""
def ratio_interval(a,b,c,d):
    assert d[0]>c[1]
    vals=[65536*(y-x)/(v-u) for x in a for y in b for u in c for v in d]
    return math.floor(min(vals)),math.ceil(max(vals))
def run():
    x=sp.symbols('x');rng=Random(54019);tested=0;variants_tested=0
    with TemporaryDirectory()as d:
        tmp=Path(d);src=tmp/'control.cpp';src.write_text(TEST);bins=[]
        for audit in (False,True):
            exe=tmp/('second' if audit else 'first')
            subprocess.run(['g++','-std=c++17','-O2','-I',P,*(['-DAUDIT'] if audit else []),src,'-o',exe],check=True);bins.append(exe)
        while tested<16:
            r=sorted(rng.sample(range(0,400),7));poly=sp.Poly(sp.prod(x-j for j in r),x);points=[]
            for j in range(7):
                points.extend(((F(a),F(b)),j) for (a,b),m in poly.intervals(eps=sp.Rational(1,10**18)))
                poly=poly.diff()
            points.sort()
            if any(a[0][1]>=b[0][0] for a,b in zip(points,points[1:])):continue
            for z in [points, [((-b,-a),j) for (a,b),j in reversed(points)]]:
                w=''.join(str(j) for iv,j in z);s=[iv for iv,j in z if j==2];q=[iv for iv,j in z if j==1]
                allq=[iv for iv,j in z if j!=0]
                zones=[ratio_interval(u,v,q[0],q[-1]) for u,v in itertools.combinations(allq,2)]
                zones=[(max(0,l),min(65536,h)) for l,h in zones];np.array(zones,dtype=np.int32).tofile(tmp/'z.cells')
                vals=[(0,0) if iv==s[0] else (65536,65536) if iv==s[-1] else ratio_interval(s[0],iv,s[0],s[-1]) for iv,j in z]
                sgaps=[(65536,65536) if u==s[0] and v==s[-1] else ratio_interval(u,v,s[0],s[-1]) for u,v in itertools.combinations(s,2)]
                spts=[iv for iv,(k,j) in zip(vals,z) if j==2][1:4];rows=[]
                for _ in range(24):
                    a=[rng.randint(-15,15) for j in range(3)];b=sum(c*iv[int(c<0)] for c,iv in zip(a,spts));rows.extend([*a,b])
                inp=[v for side in zip(*vals) for v in side]+[n for iv in sgaps for n in iv]+[24]+rows
                (tmp/'pts').write_text(' '.join(map(str,inp)))
                for exe in bins:subprocess.run([exe,w,tmp/'z',tmp/'pts'],check=True)
                def dist(a,b):return z[b][0][0]-z[a][0][1],z[b][0][1]-z[a][0][0]
                for i in range(5):
                    X=[j for j,(iv,kind) in enumerate(z) if kind==i]
                    for t in range(1,len(X)-1):
                        Y=[j for j,(iv,kind) in enumerate(z) if kind==i+t]
                        for k in range(1,len(Y)):
                            xx=sorted(dist(a,b)[1] for a,b in zip(X,X[k:]));yy=sorted(dist(a,b)[0] for a,b in zip(Y,Y[k:]))
                            m,c=len(xx),len(yy)
                            for h in range(1,c+1):
                                qt,r=divmod(m*h,c)
                                assert m*sum(yy[:h])>c*sum(xx[:qt])+(r*xx[qt] if r else 0)
                                variants_tested+=1
            tested+=1
    print(json.dumps({'integer_polynomials':tested,'orientations':2,'widths':3,'programs':2,'cpp_checks':tested*12,'difference_matrix_checks':tested*12,'spacing_checks':variants_tested}))
if __name__=='__main__':run()
