#define HEIGHT48_LIBRARY
#include "height.cpp"
#include <map>
#include <set>
#include <vector>
int main(int argc,char** argv){
    if(argc!=3)return 1;
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string w;
    std::map<std::string,std::vector<std::array<long long,6>>> data;
    while(in>>w){std::array<long long,6> r;for(auto& u:r)in>>u;data[w].push_back(r);}
    for(auto &entry:data){
        Target target(entry.first);int got=0;
        for(int D=6;D<30000 && got<16;D+=(D<1600?1:1+D/500)){
            bool found=false;
            for(auto& initial:entry.second){
                for(int tweak=-1;tweak<8;tweak++){
                    std::array<int,6> r;
                    for(int j=0;j<6;j++)r[j]=std::llround(double(initial[j])/initial[5]*D);
                    if(tweak>=0)r[1+tweak/2]+=tweak%2?1:-1;
                    if(std::adjacent_find(r.begin(),r.end(),std::greater_equal<int>())!=r.end())continue;
                    Vec g;for(int j=0;j<5;j++)g[j]=std::log(double(r[j+1]-r[j]));
                    std::array<double,6> norm{};
                    if(!target.evaluate(g,norm).feasible)continue;
                    out<<entry.first;for(auto x:r)out<<" "<<x;out<<"\n";found=true;got++;break;
                }
                if(found)break;
            }
        }
    }
}
