// Certificates in a chart of the five roots of P''. All pruning uses integer intervals.
#define REPLAY_WITHOUT_MAIN
#include "average_check49.cpp"
#include <numeric>
#include <sstream>
#include <tuple>
#include <cmath>
#include <set>
using W=__int128_t;
using Slope=std::pair<int,int>;
struct Interval{W lo=0,hi=0;};
Interval times(Interval x,Interval y){
    W a=x.lo*y.lo,b=x.lo*y.hi,c=x.hi*y.lo,d=x.hi*y.hi;
    return {std::min({a,b,c,d}),std::max({a,b,c,d})};
}
struct Slice{
    std::array<int,15> index{};std::array<int,5> anchor{};std::vector<Slope> less,more;
    Slice(std::string t,unsigned q,unsigned p){
        std::array<int,5> used{};
        for(int i=0;i<15;i++){
            int d=t[i]-'0';check(d>=0&&d<=4&&used[d]<5-d,"bad order");
            if(!d)anchor[used[d]]=i;index[i]=reducedOffset(d)+used[d]++;
            ((q>>i)&1?more:less).emplace_back(i,i);
            for(int j=i+1;j<15;j++)if(((p>>i)^(p>>j))&1)((p>>j)&1?more:less).emplace_back(i,j);
        }
    }
};
using Distances=std::array<std::array<Bound,15>,5>;
struct Box{
    std::array<int,15> l{},h{};Distances dist;bool empty=false;
    const Slice& pat;Three lo,hi;
    Box(const Slice& p,Three low,Three high):pat(p),lo(low),hi(high){
        auto left=reducedBounds(lo),right=reducedBounds(hi);
        for(int i=0;i<15;i++){l[i]=left[p.index[i]].first;h[i]=right[p.index[i]].second;}
        for(int j=1;j<15;j++)l[j]=std::max(l[j],l[j-1]);
        for(int j=13;j>=0;j--)h[j]=std::min(h[j],h[j+1]);
        for(int j=0;j<15;j++)if(l[j]>h[j]||(j&&l[j-1]>=h[j])){empty=true;return;}
        for(int k=0;k<5;k++){
            const int origin=p.anchor[k];auto L=left,H=right;
            int a=k==0?0:k==4?scale:lo[k-1],b=k==0?0:k==4?scale:hi[k-1];
            if(k>0&&k<4){
                Three u=lo,v=hi;
                for(int j=k-1;j<3;j++)u[j]=std::max(u[j],b);
                for(int j=0;j<k;j++)v[j]=std::min(v[j],a);
                L=reducedBounds(u);H=reducedBounds(v);
            }
            auto& d=dist[k];
            for(int i=0;i<15;i++){
                d[i]={std::max(l[i]-h[origin],L[p.index[i]].first-b),std::min(h[i]-l[origin],H[p.index[i]].second-a)};
                if(i==origin)d[i]={0,0};
            }
            for(int i=1;i<15;i++)d[i].first=std::max(d[i].first,d[i-1].first);
            for(int i=13;i>=0;i--)d[i].second=std::min(d[i].second,d[i+1].second);
            for(int i=0;i<15;i++)if(d[i].first>d[i].second||(i&&d[i-1].first>=d[i].second)){empty=true;return;}
        }
    }
    Interval delta(int a,int b)const{
        if(a==b)return {0,0};
        int x=l[a]-h[b],y=h[a]-l[b];
        for(auto& d:dist){x=std::max(x,d[a].first-d[b].second);y=std::min(y,d[a].second-d[b].first);}
        if(a<b)y=std::min(y,0);else x=std::max(x,0);
        return {x,y};
    }
    std::map<std::array<int,3>,Interval> cache;
    Interval triple(int a,int b,int c){
        std::array<int,3> key{a,b,c};std::sort(key.begin(),key.end());
        auto it=cache.find(key);if(it!=cache.end())return it->second;
        // Homogeneous coefficients of the product of five linear forms on the triangle.
        Interval u[6][6]{};u[0][0]={1,1};
        for(int k=0;k<5;k++){
            Interval next[6][6]{};
            for(int i=0;i<=k;i++)for(int j=0;j<=k-i;j++){
                for(int m=0;m<3;m++){
                    auto [lo,hi]=dist[k][key[m]];auto v=times(u[i][j],{lo,hi});
                    auto& s=next[i+(m==0)][j+(m==1)];s.lo+=v.lo;s.hi+=v.hi;
                }
            }
            for(int i=0;i<6;i++)for(int j=0;j<6;j++)u[i][j]=next[i][j];
        }
        constexpr int fac[]={1,1,2,6,24,120};Interval total;
        for(int i=0;i<=5;i++)for(int j=0;j<=5-i;j++){
            int w=fac[i]*fac[j]*fac[5-i-j];total.lo+=w*u[i][j].lo;total.hi+=w*u[i][j].hi;
        }
        return cache[key]=total;
    }
    bool path(int a,int b,int c,int d){
        // H[a,b]-H[c,d] = (a-c)H[a,b,c] + (b-d)H[b,c,d].
        W sum=0;
        if(a!=c)sum+=times(delta(a,c),triple(a,b,c)).lo;
        if(b!=d)sum+=times(delta(b,d),triple(b,c,d)).lo;
        return sum>=0;
    }
    bool refutes(Slope f,Slope g){
        auto [a,b]=f;auto[c,d]=g;
        return path(a,b,c,d)||path(b,a,d,c)||path(a,b,d,c)||path(b,a,c,d);
    }
    std::vector<std::pair<Slope,Slope>> nominate(){
        // Approximate central evaluations only rank candidates for exact testing.
        std::array<long double,6> poly{};poly[0]=1;int n=0;
        std::array<long double,15> x{},G{},J{};for(int j=0;j<15;j++)x[j]=(l[j]+h[j])/(2.L*scale);
        for(int k:pat.anchor){
            for(int j=n+1;j>=0;j--)poly[j]=(j?poly[j-1]:0)-poly[j]*x[k];n++;
        }
        for(int j=0;j<15;j++){
            for(int i=5;i>=0;i--){G[j]=G[j]*x[j]+poly[i]/(i+1);J[j]=J[j]*x[j]+poly[i]/((i+1)*(i+2));}
            G[j]*=x[j];J[j]*=x[j]*x[j];
        }
        auto value=[&](Slope v){auto[a,b]=v;return x[b]-x[a]<1e-14L?G[a]:(J[b]-J[a])/(x[b]-x[a]);};
        using Scored=std::pair<long double,Slope>;
        std::array<Scored,3> low,upper;
        low.fill({-1e40L,{-1,-1}});upper=low;
        auto put=[](auto& arr,Scored s){for(int i=0;i<3;i++)if(s>arr[i])std::swap(s,arr[i]);};
        for(auto z:pat.less)put(low,{value(z),z});for(auto z:pat.more)put(upper,{-value(z),z});
        std::vector<std::pair<Slope,Slope>> out;
        for(int n=0;n<5;n++)for(int i=0;i<3;i++){int j=n-i;if(j<0||j>=3||low[i].first+upper[j].first < -1e-17L)continue;out.emplace_back(low[i].second,upper[j].second);}
        return out;
    }
};
struct Solver{
    const Slice& s;int visited=0,budget,depth;std::vector<std::array<int,5>> proof;
    bool solve(Three lo,Three hi,int k){
        if(++visited>budget)return false;
        Box box(s,lo,hi);
        if(box.empty){proof.push_back({1});return true;}
        for(auto [f,g]:box.nominate())if(box.refutes(f,g)){
            proof.push_back({2,f.first,f.second,g.first,g.second});return true;
        }
        int j=0;for(int i=1;i<3;i++)if(hi[i]-lo[i]>hi[j]-lo[j])j=i;
        if(k>=depth||hi[j]-lo[j]<=1)return false;
        int m=(lo[j]+hi[j])/2;Three v=hi,u=lo;
        for(int i=0;i<=j;i++)v[i]=std::min(v[i],m);
        for(int i=j;i<3;i++)u[i]=std::max(u[i],m);
        proof.push_back({0,j,m,0,0});return solve(lo,v,k+1)&&solve(u,hi,k+1);
    }
};
int main(int argc,char**argv){
    std::ifstream in(argv[1]);std::ofstream proof(argv[2]);std::string t;unsigned q,p;
    while(in>>t>>q>>p){
        Slice s(t,q,p);Solver solver{s,0,std::stoi(argv[3]),std::stoi(argv[4]),{}};
        if(!solver.solve({0,0,0},{scale,scale,scale},0))continue;
        proof<<t<<" "<<q<<" "<<p<<" "<<solver.proof.size()<<"\n";
        for(auto r:solver.proof){
            proof<<r[0];for(int i=1;i<=(r[0]==0?2:r[0]==1?0:4);i++)proof<<" "<<r[i];proof<<"\n";
        }
        proof.flush();
    }
}
