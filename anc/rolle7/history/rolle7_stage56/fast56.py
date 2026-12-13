"""A numerical feasibility filter for repeated searches on the same polynomial template."""
from base56 import *
import subprocess,os
PREFIX=r'''
#include <cstdint>
#include <random>
'''
SUPPORT=r'''
struct Samples{
    static constexpr int chunks=8;
    using Bits=std::array<uint64_t,chunks>;
    int n;const std::vector<Space>& t;const std::vector<Poly>& polys;
    std::vector<Bits> pos,neg;
    Samples(int dim,const std::vector<Space>& s,const std::vector<Poly>& p):n(dim),t(s),polys(p),pos(p.size()),neg(p.size()){
        std::mt19937_64 rnd(56581277);
        for(int k=0;k<64*chunks;k++){
            Vec u(n);double sum=0;
            for(double& x:u){double v=std::generate_canonical<double,53>(rnd);x=std::exp((v-.5)*(k%3==0?2.:k%3==1?7.:16.));sum+=x;}for(auto& x:u)x/=sum;
            std::vector<Vec> mon;
            for(const auto& sp:t){Vec v;for(size_t j=0;j<sp.idx.size();j++){double z=sp.weight[j];for(int i=0;i<n;i++)for(int h=0;h<sp.idx[j][i];h++)z*=u[i];v.push_back(z);}mon.push_back(v);}
            uint64_t bit=uint64_t(1)<<(k%64);
            for(size_t j=1;j<polys.size();j++){auto& p=polys[j];double v=std::inner_product(p.x.begin(),p.x.end(),mon[p.deg].begin(),0.);
                if(v>0)pos[j][k/64]|=bit;else if(v<0)neg[j][k/64]|=bit;}
        }
    }
    bool overlap(const std::vector<int>& ids){
        Bits alive;alive.fill(~uint64_t(0));
        for(auto id:ids){const auto& test=id<0?neg[-id]:pos[id];uint64_t all=0;
            for(int k=0;k<chunks;k++){alive[k]&=test[k];all|=alive[k];}if(!all)return false;}
        return true;
    }
};
'''
def install(d):
    src=(S55/'cone55.cpp').read_text();i=src.index('int main(');src=PREFIX+src[:i]+SUPPORT+src[i:]
    a=src.index('    std::string w;while');b=src.index('        in>>count;for(int j=0;j<count;j++)',a)
    src=src[:a]+'''    Samples samples(dim,spaces,polys);std::string w;while(in>>w){int count;in>>count;std::vector<int> ids(count);for(int& id:ids)in>>id;
        bool skip=samples.overlap(ids);std::vector<Poly> rows;
        if(!skip){for(int id:ids){auto p=polys.at(std::abs(id));if(id<0)for(double& x:p.x)x=-x;p.id=id;rows.push_back(std::move(p));}}
'''+src[b:]
    src=src.replace('        assert(in);Shape start','        assert(in);if(skip)continue;Shape start')
    src=src.replace('struct Solver{','static bool hasCandidate=false;static Vec candidate;\nstruct Solver{')
    src=src.replace('if(point||depth>=72||active.empty())return false;','''if(point){
            if(!hasCandidate){candidate.assign(dim,0);for(int i=0;i<dim;i++)for(int j=0;j<dim;j++)candidate[j]+=box[i][j]/dim;hasCandidate=true;}return false;
        }
        if(depth>=72||active.empty())return false;''')
    src=src.replace('static constexpr int chunks=8;','static constexpr int chunks=24;int next=512;')
    src=src.replace('for(int k=0;k<64*chunks;k++){','for(int k=0;k<512;k++){')
    src=src.replace('    bool overlap(const std::vector<int>& ids){','''    void remember(const Vec& u){
        const int k=next;next++;if(next==64*chunks)next=512;uint64_t bit=uint64_t(1)<<(k%64);
        std::vector<Vec> mon;
        for(const auto& sp:t){Vec v;for(size_t j=0;j<sp.idx.size();j++){double z=sp.weight[j];for(int i=0;i<n;i++)for(int h=0;h<sp.idx[j][i];h++)z*=u[i];v.push_back(z);}mon.push_back(v);}
        for(size_t j=1;j<polys.size();j++){auto& p=polys[j];double v=std::inner_product(p.x.begin(),p.x.end(),mon[p.deg].begin(),0.);
            pos[j][k/64]&=~bit;neg[j][k/64]&=~bit;
            if(v>0)pos[j][k/64]|=bit;else if(v<0)neg[j][k/64]|=bit;}
    }
    bool overlap(const std::vector<int>& ids){''')
    src=src.replace('Solver solver(spaces,dim,std::stoi(argv[4]));','hasCandidate=false;Solver solver(spaces,dim,std::min('+('360' if d.name=='critical' else '1500')+',std::stoi(argv[4])));')
    src=src.replace('out.flush();}\n    }','out.flush();}else if(hasCandidate){samples.remember(candidate); }\n    }')
    path=d/'fast.cpp';path.write_text(src);exe=d/'filtered';subprocess.run(['g++','-O3','-std=c++17',path,'-o',exe],check=True);os.replace(exe,d/'cone')
if __name__=='__main__':
    for name in sys.argv[1:]:install(W/name)
