#pragma once
#include <array>
#include <vector>
#include <map>
#include <algorithm>
namespace extrema_check {
using Integer=__int128_t;
using Range=std::pair<Integer,Integer>;
using Bounds=std::pair<int,int>;
int floor_q(int x,int q){int rem=(x%q+q)%q;return (x-rem)/q;}
int ceil_q(int x,int q){return -floor_q(-x,q);}
Bounds knot(Bounds a,Bounds b,int weight,int total){
    return {floor_q(a.first*(total-weight)+b.first*weight,total),
            ceil_q(a.second*(total-weight)+b.second*weight,total)};
}
struct ExtremumVerifier{
    std::array<std::array<int,5>,8> roots;
    std::array<std::array<Integer,7>,8> coeff{};
    std::array<Bounds,15> fixed;
    std::vector<std::pair<Bounds,Bounds>> branches;
    std::vector<int> ids,signs;
    std::array<std::map<int,Integer>,8> values;
    std::array<Range,8> lower,upper,level;
    int maskP,maskQ;
    ExtremumVerifier(const PatternB& p,const LeafCheck& leaf,Frame a,Frame b):maskP(p.pm),maskQ(p.qm){
        for(int v=0;v<8;v++){
            roots[v]=a;for(int j=1;j<=3;j++)if(v&(1<<(j-1)))roots[v][j]=b[j];
            for(int set=0;set<32;set++){
                int exponent=6-__builtin_popcount((unsigned)set);Integer base=420/exponent;
                for(int j=0;j<5;j++)if(set&(1<<j))base*=-roots[v][j];
                coeff[v][exponent]+=base;
            }
        }
        for(int i=0;i<15;i++)fixed[i]={leaf.lo[i],leaf.hi[i]};
        auto add_root=[&](Bounds l,Bounds h){
            int k=branches.size();ids.push_back(15+k);signs.push_back(1-k%2);
            branches.emplace_back(l,h);
        };
        add_root({-N/4,-N/4},{0,0});
        for(int j=0;j<15;j++){
            ids.push_back(j);signs.push_back((p.pm>>j)&1);
            if(j<14 && ((p.qm>>j)&1)!=((p.qm>>(j+1))&1))add_root(fixed[j],fixed[j+1]);
        }
        add_root({N,N},{5*N/4,5*N/4});
        require(ids.size()==21&&!(p.qm&1)&&!(p.qm&(1<<14)),"wrong extremum branches");
    }
    Integer qval(int v,int x){
        auto it=values[v].find(x);if(it!=values[v].end())return it->second;
        Integer sum=0,power=1;for(int j=1;j<=6;j++){power*=x;sum+=power*coeff[v][j];}
        return values[v][x]=sum;
    }
    Range qrange(int v,Bounds iv){
        auto u=qval(v,iv.first),w=qval(v,iv.second);Range r{std::min(u,w),std::max(u,w)};
        for(int z:roots[v])if(z>=iv.first&&z<=iv.second){
            auto e=qval(v,z);r.first=std::min(e,r.first);r.second=std::max(e,r.second);
        }
        return r;
    }
    Range secant(int v,Bounds a,Bounds b){
        // 840 times the integral of J' along the segment, symmetric rule.
        const int half[]={41,216,27,272};
        Range s{0,0};
        for(int k=0;k<7;k++){
            auto [l,h]=qrange(v,knot(a,b,k,6));int m=half[std::min(k,6-k)];
            s.first+=m*l;s.second+=m*h;
        }
        return s;
    }
    int direction(int a,int b)const{
        require(a>=0&&a<=b&&b<15,"fixed markers out of range");
        return a==b?(((maskQ>>a)&1)?1:-1):((maskP>>b)&1)-((maskP>>a)&1);
    }
    void read_forms(int a,int b,int c,int d){
        require(direction(a,b)==-1&&direction(c,d)==1,"forms do not bound slope");
        for(int v=0;v<8;v++){
            lower[v]=secant(v,fixed[a],fixed[b]);upper[v]=secant(v,fixed[c],fixed[d]);
        }
    }
    Bounds locate(int id){
        if(id<15)return fixed[id];
        int k=id-15,lo=0,hi=16;auto [a,b]=branches.at(k);
        // Exhaust all grid probes, independently of discovery's binary searches.
        for(int m=0;m<=16;m++){
            bool nonpos=true,nonneg=true;Bounds segment=knot(a,b,m,16);
            for(int v=0;v<8&&(nonpos||nonneg);v++){
                auto [L,H]=qrange(v,segment);
                nonpos&=H*6720<=level[v].first;nonneg&=L*6720>=level[v].second;
            }
            if(k%2==0?nonneg:nonpos)lo=std::max(lo,m);
            if(k%2==0?nonpos:nonneg)hi=std::min(hi,m);
        }
        return {knot(a,b,lo,16).first,knot(a,b,hi,16).second};
    }
    bool check(int start,int end,int u,int w){
        require(u>=0&&u<w&&w<21&&signs[u]!=signs[w],"bad signed marker pair");
        for(int v=0;v<8;v++){
            Range s{(8-start)*lower[v].first+start*upper[v].first,(8-start)*lower[v].second+start*upper[v].second};
            Range e{(8-end)*lower[v].first+end*upper[v].first,(8-end)*lower[v].second+end*upper[v].second};
            level[v]={std::min(s.first,e.first),std::max(s.second,e.second)};
        }
        Bounds a=locate(ids[u]),b=locate(ids[w]);
        if(a.first>a.second||b.first>b.second||a.first>=b.second)return true;
        for(int v=0;v<8;v++){
            Range z=secant(v,a,b);
            if(signs[w]?(8*z.second>level[v].first):(8*z.first<level[v].second))return false;
        }
        return true;
    }
};
}
