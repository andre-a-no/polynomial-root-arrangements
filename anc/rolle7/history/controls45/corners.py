"""Check archived marker bounds against independently isolated SymPy real roots."""
from pathlib import Path
import itertools,json,random,subprocess,sys,zipfile
import sympy as sp
base=Path(__file__).resolve().parent
archive=Path(sys.argv[1])
with zipfile.ZipFile(archive) as z:
    source=z.read('rolle7_stage45/replay.cpp').decode()
driver='''int main(){Point p;while(std::cin>>p[0]>>p[1]>>p[2]>>p[3]){for(auto v:enclose(p))std::cout<<v.first<<" "<<v.second<<" ";std::cout<<"\\n";}}'''
(base/'bounds.cpp').write_text('#define REPLAY_WITHOUT_MAIN\n'+source+'\n'+driver)
subprocess.run(['g++','-std=c++17','-O2',base/'bounds.cpp','-o',base/'bounds'],check=True)
scale=65536
rng=random.Random(437174)
points=set(itertools.combinations_with_replacement([0,1,scale//2,scale-1,scale],4))
while len(points)<120:
    points.add(tuple(sorted(rng.randrange(scale+1) for _ in range(4))))
points=sorted(points)
raw=subprocess.run([base/'bounds'],input=''.join(' '.join(map(str,p))+'\n' for p in points),check=True,capture_output=True,text=True).stdout.splitlines()
assert len(raw)==len(points)
x=sp.symbols('x')
checks=0
for point,line in zip(points,raw):
    roots=(0,*point,scale)
    poly=sp.Poly(sp.prod(x-r for r in roots),x)
    values=list(map(int,line.split()))
    assert len(values)==42
    observed=list(zip(values[::2],values[1::2]))
    pos=0
    for degree in range(6,0,-1):
        intervals=poly.intervals(eps=sp.Rational(1,10**9))
        expected=[(lo,hi) for (lo,hi),order in intervals for _ in range(order)]
        assert len(expected)==degree
        for (lo,hi),(a,b) in zip(expected,observed[pos:pos+degree]):
            assert a<=lo<=hi<=b,(point,degree,(lo,hi),(a,b))
        pos+=degree
        poly=poly.diff()
    checks+=pos
print('Independently isolated',checks,'ordered root markers across',len(points),'corners.',flush=True)
(base/'corners.json').write_text(json.dumps({'grid':scale,'corners':len(points),'markers':checks,'sympy':sp.__version__})+'\n')
