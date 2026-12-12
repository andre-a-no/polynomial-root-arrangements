// Numerical proposals along P(x)+a*x+b. Exact root isolation is performed separately.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <iostream>
using T=long double;
using Roots=std::vector<T>;
using Mark=std::pair<T,int>;
using Hit=std::pair<std::string,bool>;
std::unordered_map<std::string,std::map<unsigned,Hit>> targets;
std::set<std::string> seen;
T product(const Roots& r,T t){T v=1;for(auto u:r)v*=t-u;return v;}
Roots derivative(const Roots& r){
    Roots out;
    for(size_t j=1;j<r.size();j++){
        T a=r[j-1],b=r[j];
        for(int it=0;it<56;it++){T m=(a+b)/2;if(m<=a||m>=b)break;T s=0;for(auto t:r)s+=1/(m-t);if(s>0)a=m;else b=m;}
        out.push_back((a+b)/2);
    }
    return out;
}
void sweep(const Roots& source,std::ostream& out){
    std::vector<Mark> fixed;auto roots=derivative(source);Roots peaks=roots;
    for(int k=1;k<=5;k++){
        for(auto v:roots)fixed.push_back({v,k});
        if(k<5)roots=derivative(roots);
    }
    T low=-1e30L,high=1e30L;
    for(int i=0;i<5;i++){T val=product(source,peaks[i]);if(i%2==0)low=std::max(low,val);else high=std::min(high,val);}
    if(!(low<high))return;
    Roots levels{low,high};for(auto [v,k]:fixed){T y=product(source,v);if(low<y&&y<high)levels.push_back(y);}
    std::sort(levels.begin(),levels.end());levels.erase(std::unique(levels.begin(),levels.end()),levels.end());
    for(size_t j=1;j<levels.size();j++)for(T mix:{.22L,.5L,.78L}){
        T alpha=levels[j-1]+mix*(levels[j]-levels[j-1]);auto markers=fixed;
        Roots r;
        for(int k=0;k<6;k++){
            T a=k?peaks[k-1]:-2,b=k==5?3:peaks[k];
            for(int it=0;it<55;it++){T m=(a+b)/2;bool above=product(source,m)>alpha;if(above==(k%2==0))a=m;else b=m;}
            T z=(a+b)/2;r.push_back(z);markers.emplace_back(z,0);
        }
        std::sort(markers.begin(),markers.end());std::string tail;
        for(auto m:markers)tail+=char('0'+m.second);
        auto it=targets.find(tail);if(it==targets.end())continue;
        std::array<T,21> H{};
        const T x[]={.0694318442029737124L,.330009478207571868L,.669990521792428132L,.930568155797026288L};
        const T weight[]={.1739274225687269287L,.3260725774312730713L,.3260725774312730713L,.1739274225687269287L};
        for(int k=1;k<21;k++){
            T a=markers[k-1].first,delta=markers[k].first-a,av=0;
            for(int h=0;h<4;h++)av+=weight[h]*product(r,a+x[h]*delta);
            H[k]=H[k-1]+delta*av;
        }
        std::array<int,21> order;std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int a,int b){return H[a]>H[b];});
        unsigned m=0;
        for(int p:order){
            m|=1u<<p;auto hit=it->second.find(m);if(hit==it->second.end())continue;
            auto [w,flip]=hit->second;if(!seen.insert(w).second)continue;
            out<<w;for(int z=0;z<6;z++){
                T pos=flip?(r[5]-r[5-z]):(r[z]-r[0]);
                out<<" "<<std::llround(pos/(r[5]-r[0])*1000000000000.L);
            }
            out<<std::endl;
        }
    }
}
int main(int argc,char** argv){
    std::ifstream ws(argv[1]);std::string word;
    while(ws>>word){auto w=word;for(bool reverse:{false,true}){
        if(reverse)std::reverse(w.begin(),w.end());unsigned m=0;int left=7;std::string tail;
        for(char c:w){if(c=='0')--left;else{if(left%2==0)m|=1u<<tail.size();tail+=char(c-1);}}
        targets[tail][m]={word,reverse};
    }}
    std::ifstream seeds(argv[2]);std::ofstream out(argv[3]);std::string line;int steps=0;
    while(std::getline(seeds,line)){Roots r;std::istringstream ss(line);T x;while(ss>>x)r.push_back(x);if(r.size()==7)r=derivative(r);
        if(r.size()==6){T h=r.back()-r.front(),a=r[0];for(auto& u:r)u=(u-a)/h;sweep(r,out);steps++;}}
    std::cerr<<steps<<" seeds, "<<seen.size()<<" candidate words\n";
    return 0;
}
