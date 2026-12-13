from pathlib import Path
import subprocess
from generic59 import regular

def build(parent,dest,data):
    dest.mkdir(exist_ok=True,parents=True)
    s=(parent/'mixed.cpp').read_text()
    table=','.join('{'+','.join(str(int(regular((d,e)))) for e in range(-1,7))+'}' for d in range(-1,7))
    s=s.replace('struct Shape','int regular[8][8]={'+table+'};\nstruct Shape')
    s=s.replace('if(!(shape.finite&(1<<mask)))return 0;', 'if(!regular[kind[0]+1][kind[1]+1])return 0;')
    s=s.replace('auto enqueue=', 'if((w.s.compare(0,7,"0123456")==0 && v[0]>=14 && sextics.count(w.s.substr(7)))||(w.s.compare(21,7,"6543210")==0 && v[1]<=42 && sextics.count(w.s.substr(0,21))))return 0;\n        auto enqueue=')
    s=s.replace('ifstream f(argv[1]);','ifstream cat(argv[1]);string tail;while(cat>>tail)sextics.insert(tail);assert(sextics.size()==2706); ++argv;--argc;ifstream f(argv[1]);')
    (dest/'mix59.cpp').write_text(s)
    subprocess.run(['g++','-std=c++17','-O3',dest/'mix59.cpp','-o',dest/'mix59'],check=True)
    lines=[]
    for row in (data/'two.dat').read_text().splitlines():
        name,k,m,end,*rest=row.split()
        if end!='1':continue
        vals=list(rest[:42])
        for a,b in zip(rest[42::2],rest[43::2]):
            assert a==b;vals.extend([int(a=='0'),a])
        lines.append(' '.join(map(str,[name,k,15,*vals])))
    (data/'mixed.dat').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':
    import sys
    build(*map(Path,sys.argv[1:]))
