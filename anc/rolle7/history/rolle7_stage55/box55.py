from base55 import *
from project55 import extra_rows,positions
from checkcone55 import discovery
from fractions import Fraction
from itertools import permutations
from concurrent.futures import ThreadPoolExecutor
import subprocess,time,math
K=65536
def boxes(rows,dim):
    lo=[0]*dim;hi=[K]*dim
    for a in rows:
        for i in range(dim):
            other={a[j] for j in range(dim) if j!=i}
            if len(other)!=1:continue
            c=other.pop();d=a[i]-c
            if not d:continue
            f=Fraction(-c*K,d)
            if d>0:lo[i]=max(lo[i],math.floor(f))
            else:hi[i]=min(hi[i],math.ceil(f))
    for loop in range(3):
        for i in range(dim):
            lo[i]=max(lo[i],K-sum(hi[:i]+hi[i+1:]));hi[i]=min(hi[i],K-sum(lo[:i]+lo[i+1:]))
    if any(a>=b for a,b in zip(lo,hi)):return []
    omit=max(range(dim),key=lambda j:hi[j]-lo[j]);ids=tuple(j for j in range(dim) if j!=omit);allboxes=[]
    for perm in permutations(ids):
        x=lo.copy();x[omit]=K-sum(x[j] for j in ids);vs=[x.copy()]
        for j in perm:x[omit]-=hi[j]-lo[j];x[j]=hi[j];vs.append(x.copy())
        allboxes.append(vs)
    return allboxes
def build(tmp):
    s=(P/'cone55.cpp').read_text();i=s.index('int main(');s=s[:i]+(P/'box55.hpp').read_text()+'\n'+s[i:]
    a=s.index('        assert(in);Shape start');b=s.index('\n    }',a)
    s=s[:a]+'''        int total;in>>total;bool success=true;std::vector<std::string> log;
        for(int cell=0;cell<total;cell++){
            Shape shape{};for(int a=0;a<dim;a++)for(int b=0;b<dim;b++){int v;in>>v;shape[a][b]=v/65536.;}
            if(!success)continue;
            // A feasible center of the projection leaves the word undecided in this chart.
            std::array<double,7> center{};for(int j=0;j<dim;j++)for(int i=0;i<dim;i++)center[j]+=shape[i][j]/dim;
            bool feasible=true;std::vector<Vec> mons;
            for(int d=0;d<=7;d++){Vec v;for(size_t k=0;k<spaces[d].idx.size();k++){
                double z=spaces[d].weight[k];for(int j=0;j<dim;j++)for(int h=0;h<spaces[d].idx[k][j];h++)z*=center[j];v.push_back(z);}mons.push_back(v);}
            for(int j=0;j<dim;j++)if(center[j]<=0)feasible=false;
            if(feasible){for(auto& r:rows)if(std::inner_product(r.x.begin(),r.x.end(),mons[r.deg].begin(),0.)<=0){feasible=false;break;}}
            if(feasible){success=false;continue;}
            std::vector<Poly> data=rows;
            for(int j=0;j<dim;j++){Vec p(dim);p[j]=1;data.push_back({-100000000-j,1,p});}
            Transform55 trans(spaces,shape,dim);for(auto& r:data)r.x=trans(r.x,r.deg);
            Solver solver(spaces,dim,std::stoi(argv[4]));Shape stdshape{};for(int j=0;j<dim;j++)stdshape[j][j]=1;
            if(!solver.run(std::move(data),stdshape,0)){success=false;continue;}
            log.push_back("T "+std::to_string(solver.log.size()));log.insert(log.end(),solver.log.begin(),solver.log.end());
        }
        if(success){out<<w<<" "<<log.size()<<"\\n";for(auto& line:log)out<<line<<"\\n";out.flush();}
'''+s[b:];f=tmp/'box.cpp';f.write_text(s);exe=tmp/'box';subprocess.run(['g++','-O3','-std=c++17',f,'-o',exe],check=True);return exe
def run():
    mode=sys.argv[1];modes=mode.split(',');binary=build(W);limit=int(sys.argv[2]);workers=int(sys.argv[3]);ws=ordered('hull')[:int(sys.argv[4])];maps={}
    for m in modes:
        d=W/m;idx={}
        for f in d.glob('*.in'):
            system=d/'system' if m.startswith('cone') else f.with_suffix('.system')
            for line in f.read_text().splitlines():
                p=line.split();nr=int(p[1]);nc=int(p[2+nr]);dim=len(positions(p[0],m)[1])-1
                cutvals=list(map(int,p[3+nr:]));cs=[cutvals[i*dim:(i+1)*dim] for i in range(nc)]
                idx[p[0]]=(system,' '.join(p[:2+nr]),cs)
        assert set(ws)<=set(idx);maps[m]=idx;(W/('box'+m)).mkdir(exist_ok=True)
    def job(args):
        m,j,sub=args;out=W/('box'+m);groups={}
        for w in sub:
            ff=W/('hull'+m)/(w+'.json.gz')
            while not ff.is_file():time.sleep(2)
            for it in range(3):
                try:raw=json.loads(gzip.decompress(ff.read_bytes()));break
                except (EOFError,json.JSONDecodeError):time.sleep(1)
            template,head,cs=maps[m][w];rows=cs+extra_rows(raw);bb=boxes(rows,len(positions(w,m)[1])-1)
            s=head+' '+str(len(rows))+' '+' '.join(str(v) for row in rows for v in row)+' '+str(len(bb))+' '+' '.join(str(v) for tri in bb for vertex in tri for v in vertex)
            groups.setdefault(template,[]).append(s)
        for k,(template,ls) in enumerate(groups.items()):
            f=out/f'{j}_{k}.job';o=f.with_suffix('.proof');f.write_text('\n'.join(ls)+'\n');subprocess.run([binary,template,f,o,str(limit)],check=True);f.unlink()
    jobs=[(m,i,ws[i*30:(i+1)*30]) for i in range((len(ws)+29)//30) for m in modes]
    with ThreadPoolExecutor(workers)as pool:
        for i,_ in enumerate(pool.map(job,jobs)):
            if (i+1)%40==0:print(i+1,len(jobs),flush=True)
    for m in modes:(W/('box'+m)/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
