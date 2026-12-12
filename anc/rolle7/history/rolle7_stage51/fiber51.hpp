#pragma once
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <tuple>
#include <map>
#include <sstream>
namespace fiber {
using I=__int128_t;
using Pair=std::pair<int,int>;
using R=std::pair<I,I>;
using A=std::array<int,15>;
constexpr int M=65536,T=8,B=16;
int lowdiv(int n,int d){return n/d-(n%d<0);}
int highdiv(int n,int d){return n/d+(n%d>0);}
Pair mix(Pair a,Pair b,int k,int n){
    return {lowdiv((n-k)*a.first+k*b.first,n),highdiv((n-k)*a.second+k*b.second,n)};
}
struct Vertex{
    std::array<int,5> r;
    std::array<I,7> q{};
    Vertex(std::array<int,5> roots):r(roots){
#ifdef FIBER_REPLAY
        for(int subset=0;subset<32;subset++){
            int power=6-__builtin_popcount((unsigned)subset);I c=420/power;
            for(int j=0;j<5;j++)if((subset>>j)&1)c*=-r[j];
            q[power]+=c;
        }
#else
        std::array<I,6> s{};s[0]=1;int n=0;
        for(int x:r){for(int k=n+1;k>=0;k--)s[k]=(k?s[k-1]:0)-x*s[k];n++;}
        for(int j=0;j<6;j++)q[j+1]=s[j]*(420/(j+1));
#endif
    }
    I at(int x)const{
#ifdef FIBER_REPLAY
        I ans=0,power=1;for(int k=1;k<=6;k++){power*=x;ans+=q[k]*power;}return ans;
#else
        I v=0;for(int k=6;k>0;k--)v=(v+q[k])*x;return v;
#endif
    }
    R range(Pair u)const{
        I a=at(u.first),b=at(u.second),l=std::min(a,b),h=std::max(a,b);
        for(int x:r)if(u.first<x&&x<u.second){I z=at(x);l=std::min(l,z);h=std::max(h,z);}
        return {l,h};
    }
    R mean(Pair x,Pair y)const{
        // Closed seven-point Newton-Cotes rule, exact through degree seven.
        constexpr int w[7]={41,216,27,272,27,216,41};
        if(x==y&&x.first==x.second){I z=at(x.first)*840;return {z,z};}
        R out{};for(int j=0;j<=6;j++){
            auto [l,h]=range(mix(x,y,j,6));out.first+=w[j]*l;out.second+=w[j]*h;
        }
        return out;
    }
};
struct Mark{int id;bool plus;};
struct Cell{
    const A& l;const A& h;int qm,pm;
    std::vector<Vertex> vertices;
    std::array<Pair,6> left{},right{};
    std::vector<Mark> order;
    using ByCorner=std::array<R,8>;
    ByCorner F,G;
    std::map<std::pair<int,int>,ByCorner> probes;
    bool valid=true;
    Cell(const A& L,const A& H,std::array<int,3> a,std::array<int,3> b,int q,int p):l(L),h(H),qm(q),pm(p){
        for(int v=0;v<8;v++){
            std::array<int,5> roots{0,0,0,0,M};
            for(int i=0;i<3;i++)roots[i+1]=(v>>i)&1?b[i]:a[i];
            vertices.emplace_back(roots);
        }
        int k=0;
        left[k]={-M/4,-M/4};right[k]={0,0};order.push_back({15,true});k++;
        for(int i=0;i<15;i++){
            order.push_back({i,bool((p>>i)&1)});
            if(i<14&&(((q>>i)^(q>>(i+1)))&1)){
                if(k>=5){valid=false;return;}
                left[k]={l[i],h[i]};right[k]={l[i+1],h[i+1]};
                order.push_back({15+k,k%2==0});k++;
            }
        }
        if(k!=5||((q&1)!=0)||((q>>14)&1)!=0){valid=false;return;}
        left[5]={M,M};right[5]={M+M/4,M+M/4};order.push_back({20,false});
    }
    int slopeSign(Pair v)const{
        auto [a,b]=v;if(a<0||b<a||b>=15)return 0;
        if(a==b)return ((qm>>a)&1)?1:-1;
        return ((pm>>b)&1)-((pm>>a)&1);
    }
    bool setup(Pair f,Pair g){
        if(!valid||slopeSign(f)!=-1||slopeSign(g)!=1)return false;
        for(int v=0;v<8;v++){
            auto eval=[&](Pair s){int i=s.first,j=s.second;return vertices[v].mean({l[i],h[i]},{l[j],h[j]});};
            F[v]=eval(f);G[v]=eval(g);
        }
        return true;
    }
    ByCorner alpha(int i,int j)const{
        ByCorner out;for(int v=0;v<8;v++){
            auto val=[&](int t,bool upper){return (T-t)*(upper?F[v].second:F[v].first)+t*(upper?G[v].second:G[v].first);};
            out[v]={std::min(val(i,false),val(j,false)),std::max(val(i,true),val(j,true))};
        }return out;
    }
    Pair position(int id,const ByCorner& level){
        if(id<15)return {l[id],h[id]};
        int k=id-15;
        auto proves=[&](int z,bool ge){
            Pair key{k,z};auto it=probes.find(key);
            if(it==probes.end()){
                Pair point=mix(left[k],right[k],z,B);ByCorner vals;
                for(int v=0;v<8;v++)vals[v]=vertices[v].range(point);
                it=probes.emplace(key,vals).first;
            }
            for(int v=0;v<8;v++){
                R vals=it->second[v];
                if(ge?vals.first*840*T<level[v].second:vals.second*840*T>level[v].first)return false;
            }return true;
        };
        int a=0,b=B+1;while(b-a>1){int m=(a+b)/2;if(proves(m,k%2==0))a=m;else b=m;}
        int c=-1,d=B;while(d-c>1){int m=(c+d)/2;if(proves(m,k%2!=0))d=m;else c=m;}
        return {mix(left[k],right[k],a,B).first,mix(left[k],right[k],d,B).second};
    }
    bool rejects(int i,int j,int first,int second,const ByCorner& level){
        if(first<0||second>=int(order.size())||first>=second)return false;
        Mark u=order[first],v=order[second];if(u.plus==v.plus)return false;
        Pair x=position(u.id,level),y=position(v.id,level);
        if(x.first>x.second||y.first>y.second||x.first>=y.second)return true;
        for(int c=0;c<8;c++){auto [lo,hi]=vertices[c].mean(x,y);
            if(v.plus? hi*T>level[c].first : lo*T<level[c].second)return false;
        }return true;
    }
#ifndef FIBER_REPLAY
    using Real=long double;
    std::vector<std::array<int,4>> steps;
    std::array<Real,7> co{};std::array<Real,15> x{};Real f0,g0;
    Real Q(Real z)const{Real y=0;for(int k=6;k>0;k--)y=(y+co[k])*z;return y;}
    Real J(Real z)const{Real y=0;for(int k=6;k>0;k--)y=(y+co[k]/(k+1))*z;return y*z;}
    bool search(int i,int j){
        Real level=((2*T-i-j)*f0+(i+j)*g0)/(2*T);
        std::array<Real,21> xx{},yy{};
        for(int n=0;n<21;n++){
            int id=order[n].id;Real z;
            if(id<15)z=x[id];else{
                int k=id-15;Real a=(left[k].first+left[k].second)/(2.L*M),b=(right[k].first+right[k].second)/(2.L*M);
                for(int it=0;it<27;it++){Real m=(a+b)/2;if((Q(m)>level)==(k%2==0))a=m;else b=m;}z=(a+b)/2;
            }xx[n]=z;yy[n]=J(z)-level*z;
        }
        std::vector<std::tuple<Real,int,int>> candidates;
        for(int a=0;a<20;a++)for(int b=a+1;b<21;b++){
            if(order[a].plus==order[b].plus)continue;
            Real viol=(order[b].plus?-1:1)*(yy[b]-yy[a]);
            if(viol>=-1e-20L)candidates.emplace_back(viol/std::max<Real>(.000001L,xx[b]-xx[a]),a,b);
        }
        if(candidates.empty())return false;
        std::sort(candidates.rbegin(),candidates.rend());
        auto levels=alpha(i,j);
        for(int n=0;n<std::min<int>(6,candidates.size());n++){auto [score,a,b]=candidates[n];
            if(rejects(i,j,a,b,levels)){steps.push_back({i,j,a,b});return true;}
        }
        return j-i>1 && search(i,(i+j)/2) && search((i+j)/2,j);
    }
    std::string discover(std::array<int,5> anchors,const std::vector<Pair>& lower,const std::vector<Pair>& upper){
        if(!valid)return {};
        std::array<Real,6> poly{};poly[0]=1;int n=0;
        for(int i=0;i<15;i++)x[i]=(l[i]+h[i])/(2.L*M);
        for(int k:anchors){for(int j=n+1;j>=0;j--)poly[j]=(j?poly[j-1]:0)-x[k]*poly[j];n++;}
        for(int k=0;k<6;k++)co[k+1]=poly[k]/(k+1);
        auto eval=[&](Pair s){auto[a,b]=s;return std::abs(x[b]-x[a])<1e-14L?Q(x[a]):(J(x[b])-J(x[a]))/(x[b]-x[a]);};
        Pair f=lower[0],g=upper[0];f0=eval(f);g0=eval(g);
        for(auto z:lower){Real v=eval(z);if(v>f0){f=z;f0=v;}}
        for(auto z:upper){Real v=eval(z);if(v<g0){g=z;g0=v;}}
        if(!setup(f,g)||!search(0,T))return {};
        std::ostringstream s;s<<f.first<<' '<<f.second<<' '<<g.first<<' '<<g.second<<' '<<steps.size();
        for(auto row:steps)for(int z:row)s<<' '<<z;return s.str();
    }
#endif
};
}
