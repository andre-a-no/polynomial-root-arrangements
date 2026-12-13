from base53 import *
import subprocess
def emit_wide(tmp,check=False):
    if check:
        header=(S52/'wide.hpp').read_text().replace('    Wide operator-()const',"""
    friend bool operator==(const Wide&a,const Wide&b){return a.v==b.v;}
    friend bool operator!=(const Wide&a,const Wide&b){return a.v!=b.v;}
    friend Wide operator%(const Wide&a,const Wide&b){return Wide(mpz_class(a.v%b.v));}
    explicit operator int()const{return (int)v.get_si();}
    Wide operator-()const""")
        (tmp/'mp53.hpp').write_text(header)
        src='#include "mp53.hpp"\n'+(S52/'replay_cross.cpp').read_text()
        src=src.replace('using Exact=__int128_t','using Exact=Wide').replace('int scale=65536','int scale=1048576')
        flags=['-lgmpxx','-lgmp']
    else:
        header=(S52/'int192.h').read_text().replace('    SmallWide operator-()const',"""
    friend bool operator==(SmallWide a,SmallWide b){return wide_cmp(a.a,b.a)==0;}
    friend SmallWide operator%(SmallWide a,SmallWide b){return a-(a/b)*b;}
    SmallWide& operator/=(SmallWide b){a=wide_div(a,b.a);return *this;}
    SmallWide operator-()const""")
        (tmp/'fast53.hpp').write_text(header)
        src='#include "fast53.hpp"\n'+(S52/'cross_chart.cpp').read_text()
        src=src.replace('using I = __int128_t','using I = SmallWide').replace('int N=1<<16','int N=1<<20').replace('nodes>=3000','nodes>=3800')
        a=src.index('struct Geometry');b=src.index('ReducedGeometry reduced;');src=src[:a]+src[a:b].replace('array<I,','array<__int128_t,')+src[b:]
        obj=tmp/'w53.o';subprocess.run(['gcc','-flto','-O3','-std=gnu2x','-c',S52/'int192.c','-o',obj],check=True)
        flags=['-flto',obj]
    cpp=tmp/('replaywide.cpp' if check else 'wide.cpp');cpp.write_text(src);exe=cpp.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17',cpp,*flags,'-o',exe],check=True)
    return exe
if __name__=='__main__':emit_wide(P.parent/'work53','check' in sys.argv)
