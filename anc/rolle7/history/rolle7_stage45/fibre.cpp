// Proposal search only. Every reported candidate must pass certify_new.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>
using Real=long double;using WordMap=std::unordered_map<unsigned,std::string>;
constexpr long long D=1LL<<42;
struct Marker{Real pos;int d;};
uint64_t code(const std::string&s){uint64_t v=0;for(char c:s)v=v*6+c-'0';return v;}
void add(std::unordered_map<uint64_t,WordMap>&m,std::string w,const std::string&can){
    std::string t;unsigned signs=0;int roots=7;
    for(char c:w){if(c=='0')roots--;else{if(!(roots%2))signs|=1u<<t.size();t+=char(c-1);}}
    m[code(t)][signs]=can;
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    std::ifstream targets(argv[1]),seeds(argv[2]);std::ofstream out(argv[3]);
    int rounds=std::stoi(argv[4]);
    std::unordered_map<uint64_t,WordMap> wanted;std::unordered_map<std::string,int> proposed;
    std::string w;while(targets>>w){std::string r=w;std::reverse(r.begin(),r.end());add(wanted,w,w);add(wanted,r,w);}
    std::mt19937_64 rng(2026120345ULL);std::uniform_real_distribution<double> unit(0,1);
    long long total=0,hits=0;std::array<long long,4> seed{};
    while(seeds>>seed[0]>>seed[1]>>seed[2]>>seed[3]){
        for(int iter=0;iter<=rounds;iter++){
            std::array<long long,6> r={0,seed[0],seed[1],seed[2],seed[3],D};
            if(iter){
                std::array<Real,5> g{};Real sum=0;
                Real step=std::pow(10.L,-4.L+4.4L*unit(rng));
                for(int j=0;j<5;j++){g[j]=(r[j+1]-r[j])*std::exp(step*(2*unit(rng)-1));sum+=g[j];}
                Real t=0;for(int j=1;j<=4;j++){t+=g[j-1];r[j]=std::llround(D*t/sum);}
            }
            if(std::adjacent_find(r.begin(),r.end(),std::greater_equal<long long>())!=r.end())continue;
            total++;
            std::array<Real,7> c{};c[0]=1;std::array<Real,6> pts{};
            std::vector<Marker> marks;marks.reserve(21);
            for(int j=0;j<6;j++){
                pts[j]=(Real)r[j]/D-0.5L;marks.push_back({pts[j],0});
                for(int k=j+1;k>0;k--)c[k]=c[k-1]-pts[j]*c[k];c[0]*=-pts[j];
            }
            Real smallest=1,largest=0;
            for(int j=0;j<5;j++){Real g=Real(r[j+1]-r[j])/D;smallest=std::min(smallest,g);largest=std::max(largest,g);}
            bool clustered=smallest*500<largest;
            std::array<Real,7> deriv=c;
            for(int d=1;d<=5;d++){
                int m=6-d;
                for(int j=0;j<=m;j++)deriv[j]=(j+1)*deriv[j+1];
                for(int k=0;k<m;k++){
                    Real a=pts[k],b=pts[k+1];int s=((m-k-1)%2?-1:1);
                    for(int i=0;i<42;i++){Real x=(a+b)/2,y=deriv[m];
                        if(!clustered){for(int j=m;j-->0;)y=y*x+deriv[j];}
                        else{
                            std::array<Real,7> sh{};sh[0]=1;
                            for(int z=0;z<6;z++){
                                Real delta=x-(Real(r[z])/D-0.5L);
                                for(int j=std::min(z+1,d);j>=1;j--)sh[j]=sh[j]*delta+sh[j-1];
                                sh[0]*=delta;
                            }
                            y=sh[d];
                        }
                        if(s*y>0)b=x;else a=x;
                    }
                    pts[k]=(a+b)/2;marks.push_back({pts[k],d});
                }
            }
            std::sort(marks.begin(),marks.end(),[](auto a,auto b){return a.pos<b.pos;});
            uint64_t tail=0;for(auto v:marks)tail=6*tail+v.d;
            auto group=wanted.find(tail);if(group==wanted.end())continue;
            std::array<std::pair<Real,int>,21> heights;Real H=0;heights[0]={0,0};
            int weights[]={41,216,27,272,27,216,41};
            for(int i=1;i<21;i++){
                Real a=marks[i-1].pos,b=marks[i].pos,integral=0;
                for(int j=0;j<7;j++){
                    Real x=a+(b-a)*j/6,z=1;
                    for(auto root:r)z*=x-(Real(root)/D-0.5L);
                    integral+=weights[j]*z;
                }
                H+=integral*(b-a)/840;heights[i]={H,i};
            }
            std::sort(heights.begin(),heights.end());
            unsigned mask=(1u<<21)-1;
            for(int i=0;i<20;i++){
                mask&=~(1u<<heights[i].second);
                if(heights[i+1].first<=heights[i].first)continue;
                auto it=group->second.find(mask);if(it==group->second.end())continue;
                if(proposed[it->second]>=3)continue;
                proposed[it->second]++;hits++;
                out<<it->second;for(auto x:r)out<<" "<<x;
                out<<" "<<std::scientific<<std::setprecision(21)<<(heights[i].first+heights[i+1].first)/2<<"\n";
            }
        }
    }
    std::cerr<<total<<" configurations, "<<hits<<" proposals, "<<proposed.size()<<" distinct proposed words\n";
}
