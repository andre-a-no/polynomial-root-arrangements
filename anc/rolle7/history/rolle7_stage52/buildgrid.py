from base52 import *
import subprocess
def sources():
    d=P/'fine';d.mkdir(exist_ok=True)
    s=(S49/'average_check49.cpp').read_text().replace('constexpr int scale=65536','constexpr int scale=4194304')
    (d/'average_check49.cpp').write_text(s)
    s=(S49/'average49.cpp').read_text().replace('constexpr int N=1<<16','constexpr int N=1<<22')
    (d/'average49.cpp').write_text(s)
    s='#include "../int192.h"\n'+(S50/'chart50.cpp').read_text().replace('using W=__int128_t','using W=SmallWide')
    (d/'grid.cpp').write_text(s)
    r='#include "../wide.hpp"\n'+(S50/'replay_chart.cpp').read_text().replace('using Big=__int128_t','using Big=Wide')
    (d/'replay_grid.cpp').write_text(r)
if __name__=='__main__':
    sources()
    subprocess.run(['gcc','-std=gnu2x','-flto','-O3','-c',str(P/'int192.c'),'-o',str(P/'int192.o')],check=True)
    for name in ['grid','replay_grid']:
        link=[str(P/'int192.o'),'-flto'] if name=='grid' else ['-lgmpxx','-lgmp']
        subprocess.run(['g++','-O3','-std=c++17','-I',str(S49),str(P/'fine'/(name+'.cpp')),*link,'-o',str(P/name)],check=True)
