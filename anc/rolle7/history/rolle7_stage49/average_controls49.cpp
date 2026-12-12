#define REPLAY_WITHOUT_MAIN
#include "average_check49.cpp"
#include <random>
#include <numeric>
namespace search_bounds {
using I=__int128_t;
constexpr int M=21;
#include "average.inc"
}
int main(){
    std::mt19937 rng(49073);int tests=0,fixedSigns=0;
    for(int sample=0;sample<160;sample++){
        std::array<int,21> x{},lo{},hi{};x.back()=scale;
        std::vector<int> input;for(int i=1;i<20;i++)input.push_back(i);
        std::shuffle(input.begin(),input.end(),rng);
        std::array<int,6> crit{0,input[0],input[1],input[2],input[3],20};std::sort(crit.begin(),crit.end());
        for(int i=1;i<20;i++)x[i]=int(rng()%(scale-1))+1;
        std::sort(x.begin(),x.end());if(std::adjacent_find(x.begin(),x.end())!=x.end())continue;
        int radius=sample%4==0?0:sample%4==1?85:sample%4==2?4500:19600;
        for(int i=0;i<21;i++){
            lo[i]=std::max(0,x[i]-int(rng()%(1+radius)));hi[i]=std::min(scale,x[i]+int(rng()%(1+radius)));
        }
        lo[0]=hi[0]=0;lo[20]=hi[20]=scale;
        for(int i=1;i<21;i++)lo[i]=std::max(lo[i],lo[i-1]);
        for(int i=19;i>=0;i--)hi[i]=std::min(hi[i],hi[i+1]);
        std::vector<int> v(crit.begin(),crit.end());
        for(int a=0;a<20;a++)for(int b=a+1;b<21;b++){
            int interior=std::count_if(v.begin(),v.end(),[&](int k){return a<k&&k<b;});
            if(interior!=1&&interior!=2)continue;
            // Directly integrate the integer power coefficients on a normalized unit interval.
            std::array<Exact,7> c{};c[0]=1;
            for(int j=0;j<6;j++)for(int h=j+1;h>=0;h--)c[h]=c[h]*(x[a]-x[crit[j]])+(h?c[h-1]*(x[b]-x[a]):0);
            Exact integral=0;for(int k=0;k<7;k++)integral+=(420/(k+1))*c[k];
            int actual=(integral>0)-(integral<0);
            auto checked=averageRange(a,b,lo,hi,crit);auto searched=search_bounds::integralSigns(lo,hi,v,a,b);
            check(checked.first<=actual&&actual<=checked.second,"verifier encloses exact value");
            check(searched[0]<=actual&&actual<=searched[1],"search encloses exact value");
            if(radius==0)check(checked.first==actual&&checked.second==actual&&searched[0]==actual&&searched[1]==actual,"exact singleton");
            tests++;fixedSigns+=checked.first==checked.second;
        }
    }
    std::cout<<tests<<" exact interval controls, "<<fixedSigns<<" fixed signs\n";
}
