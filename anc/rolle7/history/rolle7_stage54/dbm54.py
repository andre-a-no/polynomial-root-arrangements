from base54 import *
from search53 import both_shapes
from chart_run import halfspaces
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import subprocess
DISC=r"""
struct Solver{
    const Slice& s;int visited=0,budget,depth;std::vector<std::array<int,6>> proof;
    bool solve(Poly54 p,int k){
        if(++visited>budget)return false;
        if(!p.reduce()){proof.push_back({5});return true;}
        Three lo{},hi{};for(int j=1;j<=3;j++){lo[j-1]=-p.u[j][0];hi[j-1]=p.u[0][j];}
        Box box(s,lo,hi);
        for(int j=0;j<5&&!box.empty;j++){
            Three x{},y{};int a=-p.u[0][j],b=p.u[j][0];
            for(int i=1;i<=3;i++){x[i-1]=-p.u[i][j]-a;y[i-1]=p.u[j][i]-b;}
            auto A=reducedBounds(x),B=reducedBounds(y);
            for(int i=0;i<15;i++){
                auto& d=box.dist[j][i];d.first=std::max(d.first,A[s.index[i]].first+a);d.second=std::min(d.second,B[s.index[i]].second+b);
                if(d.first>d.second||(i&&box.dist[j][i-1].first>=d.second))box.empty=true;
            }
        }
        if(box.empty){proof.push_back({1});return true;}
        for(auto [f,g]:box.nominate()){
            if(box.direct(f,g)){proof.push_back({3,f.first,f.second,g.first,g.second});return true;}
            if(box.refutes(f,g)){proof.push_back({2,f.first,f.second,g.first,g.second});return true;}
        }
        for(auto v:box.hiddenCandidates())if(box.hidden(v)){proof.push_back({4,v[0],v[1],v[2],v[3],v[4]});return true;}
        int ia=-1,ib=-1;long long best=-1,den=1;
        for(int i=0;i<4;i++)for(int j=i+1;j<5;j++){
            int width=p.u[i][j]+p.u[j][i];if(width<=1)continue;
            int norm=scale/16+p.u[i][j];if(1LL*width*den>best*norm){ia=i;ib=j;best=width;den=norm;}
        }
        if(k>=depth||ia<0)return false;
        int m=-p.u[ib][ia]+int(best/2);Poly54 left=p,right=p;
        left.u[ia][ib]=m;right.u[ib][ia]=-m;proof.push_back({10,ia,ib,m});return solve(left,k+1)&&solve(right,k+1);
    }
};
"""
def build(tmp,check=False,fine=False):
    a=S52/'fine' if fine else S50
    s=(a/('replay_grid.cpp' if check and fine else 'replay_chart.cpp' if check else 'grid.cpp' if fine else 'chart50.cpp')).read_text()
    helper=(P/('check_dbm54.hpp' if check else 'dbm54.hpp')).read_text().replace('SCALE54','N' if check else 'scale')
    if not check:
        i=s.index('struct Solver{');j=s.index('int main(',i)
        s=s[:i]+helper+'\n'+DISC+'\n'+s[j:];s=s.replace('solver.solve({0,0,0},{scale,scale,scale},0)','solver.solve(Poly54{},0)')
        s=s.replace('r[0]==0?2:', 'r[0]==10?3:r[0]==0?2:')
    else:
        j=s.index('void replay(');k=s.index('    if(op==1)',j)
        s=s[:j]+helper+"""
void replay(std::istream& f,const PatternB& p,Poly54 cell,int& n){
    int op;require(n>0&&bool(f>>op),"missing node");n--;
    if(!cell.reduce()){require(op==5,"unexpected empty cell");return;}
    require(op!=5,"false clipping");
    if(op==10){
        int a,b,m;f>>a>>b>>m;require(f&&0<=a&&a<b&&b<5&&-cell.u[b][a]<m&&m<cell.u[a][b],"invalid difference split");
        auto left=cell,right=cell;left.u[a][b]=m;right.u[b][a]=-m;
        replay(f,p,left,n);replay(f,p,right,n);return;
    }
    Frame lo{},hi{};for(int i=0;i<5;i++){lo[i]=-cell.u[i][0];hi[i]=cell.u[0][i];}
    LeafCheck l(p,lo,hi);
    for(int origin=0;origin<5&&!l.empty;origin++){
        Frame x{},y{};int a=-cell.u[0][origin],b=cell.u[origin][0];
        for(int i=0;i<5;i++){x[i]=-cell.u[i][origin]-a;y[i]=cell.u[origin][i]-b;}
        require(x[0]==0&&y[0]==0&&x[4]==N&&y[4]==N&&std::is_sorted(x.begin(),x.end())&&std::is_sorted(y.begin(),y.end()),"relative frames");
        auto minimum=reduced.get(x),maximum=reduced.get(y);
        for(int i=0;i<15;i++){
            auto& v=l.rel[origin][i];v.first=std::max(v.first,minimum[p.labels[i]].lo+a);v.second=std::min(v.second,maximum[p.labels[i]].hi+b);
            if(v.second<v.first||(i&&l.rel[origin][i-1].first>=v.second))l.empty=true;
        }
    }
"""+s[k:]
        s=s.replace('replay(f,pattern,{0,0,0,0,N},{0,N,N,N,N},num)','replay(f,pattern,Poly54{},num)')
    stem=('dbmcheck' if check else 'dbmgen')+('fine' if fine else '')
    folder=tmp/(stem+'src');folder.mkdir(exist_ok=True);flags=[]
    if fine:
        for name in ['average49.cpp','average_check49.cpp']:(folder/name).write_bytes((S52/'fine'/name).read_bytes())
        s=s.replace('"../wide.hpp"','"wide.hpp"').replace('"../int192.h"','"int192.h"')
        if check:flags=['-lgmpxx','-lgmp']
        else:
            obj=tmp/(stem+'.o');subprocess.run(['gcc','-flto','-O3','-std=gnu2x','-c',S52/'int192.c','-o',obj],check=True);flags=['-flto',obj]
    f=folder/'box.cpp';f.write_text(s);exe=tmp/stem
    subprocess.run(['g++','-O3','-std=c++17','-I',S49,'-I',S52,f,*flags,'-o',exe],check=True);return exe
def run():
    mode=sys.argv[1];fine=mode=='dbmfine';rev=mode=='dbmrev';d=W/mode;d.mkdir(exist_ok=True)
    exe=build(W,False,fine);ws=ordered(mode)[:int(sys.argv[2])];sb=both_shapes();groups=defaultdict(list)
    for w in ws:
        t,q,p,flip=key(w,rev);groups[t].append((q,p,halfspaces(sb[w],flip)))
    def job(t):
        f=d/(t+'.in');c=f.with_suffix('.cuts');pr=f.with_suffix('.proof');items=sorted(groups[t])
        f.write_text(''.join(f'{t} {q} {p}\n' for q,p,cs in items))
        c.write_text(''.join(f'{t} {q} {p} {len(cs)}\n'+''.join(' '.join(map(str,[*r[:3],r[3]*(64 if fine else 1)]))+'\n' for r in cs) for q,p,cs in items))
        subprocess.run([exe,f,pr,'30000' if not fine else '17000','74',c],check=True)
    with ThreadPoolExecutor(int(sys.argv[3]))as pool:list(pool.map(job,sorted(groups,key=lambda t:-len(groups[t]))))
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
