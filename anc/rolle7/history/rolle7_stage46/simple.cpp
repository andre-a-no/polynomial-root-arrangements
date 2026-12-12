#define NEAR_LIBRARY
#include "near.cpp"
#include <map>
#include <vector>
int main(int argc,char** argv){
    if(argc!=3)return 1;
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);
    std::string w;std::array<long long,7> roots;
    std::map<std::string,std::vector<std::array<long long,7>>> initial;
    while(in>>w){for(auto &u:roots)in>>u;initial[w].push_back(roots);}
    for(auto &entry:initial){
        Model model(entry.first);
        std::vector<long long> scales;
        for(int d=7;d<=1200;d++)scales.push_back(d);
        for(int d=1211;d<15000;d+=11)scales.push_back(d);
        for(long long d=15017;d<(1LL<<48);d+=1+d/70)scales.push_back(d);
        int candidates=0;
        for(long long d:scales){
            for(auto r:entry.second){
                std::array<long long,7> small;
                for(int j=0;j<7;j++)small[j]=std::llround(R(d)*r[j]/r.back());
                if(std::adjacent_find(small.begin(),small.end(),std::greater_equal<long long>())!=small.end())continue;
                V g;for(int j=0;j<6;j++)g[j]=std::log(R(small[j+1]-small[j]));
                std::array<R,7> approximate;
                if(model.evaluate(g,approximate).fits){
                    out<<entry.first;for(auto u:small)out<<" "<<u;out<<"\n";candidates++;break;
                }
            }
            if(candidates>=24)break;
        }
    }
}
