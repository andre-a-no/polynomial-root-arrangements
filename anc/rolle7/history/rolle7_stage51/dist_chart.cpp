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
struct Primitive{
    std::array<int,5> root;
    std::array<W,8> poly{};
    std::array<W,15> Hl,Hh,Ql,Qh;
    Primitive(std::array<int,5> r,const std::array<int,15>& l,const std::array<int,15>& h):root(r){
        std::array<W,6> s{};s[0]=1;int n=0;
        for(int x:r){for(int j=n+1;j>=0;j--)s[j]=(j?s[j-1]:0)-x*s[j];n++;}
        for(int j=0;j<=5;j++)poly[j+2]=(420/((j+2)*(j+1)))*s[j];
        auto evaluate=[&](int x){
            W f=poly[7],g=0;
            for(int j=6;j>=0;j--){g=g*x+f;f=f*x+poly[j];}
            return std::pair<W,W>{f,g};
        };
        for(int j=0;j<15;j++){
            auto a=evaluate(l[j]),b=evaluate(h[j]);Hl[j]=a.first;Ql[j]=a.second;Hh[j]=b.first;Qh[j]=b.second;
        }
    }
    Interval enclosure(int a,int b,const std::array<int,15>& l,const std::array<int,15>& h)const{
        constexpr int parts=4,units=2*parts*parts;
        W dl=l[a]==l[b]?Ql[a]:(Hl[b]-Hl[a])/(l[b]-l[a]);
        W dh=h[a]==h[b]?Qh[a]:(Hh[b]-Hh[a])/(h[b]-h[a]);
        W plus=0,minus=0;
        for(int k=0;k<parts;k++){
            const int z=((parts-k)*l[a]+k*l[b])/parts;
            const int Z=((parts-k-1)*h[a]+(k+1)*h[b]+parts-1)/parts;
            Interval value{1,1};for(int r:root)value=times(value,{z-r,Z-r});
            int w=(2*parts-2*k-1)*(h[a]-l[a])+(2*k+1)*(h[b]-l[b]);
            plus+=420*std::max<W>(0,value.hi)*w;minus+=420*std::min<W>(0,value.lo)*w;
        }
        W absolute=units*420/6;for(int k=0;k<6;k++)absolute*=scale;
        return {std::max(-absolute,std::max(units*dl+minus,units*dh-plus)),std::min(absolute,std::min(units*dl+plus,units*dh-minus))};
    }
};

struct Slice{
    unsigned qmask,pmask;
    std::array<int,15> index{};std::array<int,5> anchor{};std::vector<Slope> less,more;
    Slice(std::string t,unsigned q,unsigned p){
        qmask=q;pmask=p;std::array<int,5> used{};
        for(int i=0;i<15;i++){
            int d=t[i]-'0';check(d>=0&&d<=4&&used[d]<5-d,"bad order");
            if(!d)anchor[used[d]]=i;index[i]=reducedOffset(d)+used[d]++;
            ((q>>i)&1?more:less).emplace_back(i,i);
            for(int j=i+1;j<15;j++)if(((p>>i)^(p>>j))&1)((p>>j)&1?more:less).emplace_back(i,j);
        }
    }
};
using Distances=std::array<std::array<Bound,15>,5>;
using DistKey=std::tuple<std::string,unsigned,unsigned>;
using DistRow=std::array<int,4>;
std::map<DistKey,std::vector<DistRow>> bound_table;
const std::vector<DistRow>* activeD;
void read_dist(const char* path){
    std::ifstream fi(path);std::string t;unsigned q,p;int num;
    while(fi>>t>>q>>p>>num){
        auto& dst=bound_table[{t,q,p}];
        for(int i=0;i<num;i++){DistRow r;if(!(fi>>r[0]>>r[1]>>r[2]>>r[3]))throw std::runtime_error("distance input");dst.push_back(r);}
    }
}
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
        // Constraints apply also after translating every marker by the same anchor.
        auto restrict=[&](auto& L,auto& H){
            for(int pass=0;pass<4;pass++){
                for(auto row:*activeD){
                    auto [a,b,u,v]=row;
                    L[b]=std::max(L[b],L[a]+u);H[b]=std::min(H[b],H[a]+v);
                    L[a]=std::max(L[a],L[b]-v);H[a]=std::min(H[a],H[b]-u);
                    if(L[a]>H[a]||L[b]>H[b]){empty=true;return;}
                }
                for(int i=1;i<15;i++)L[i]=std::max(L[i],L[i-1]);
                for(int i=13;i>=0;i--)H[i]=std::min(H[i],H[i+1]);
                for(int i=0;i<15;i++)if(L[i]>H[i]||(i&&L[i-1]>=H[i])){empty=true;return;}
            }
        };
        restrict(l,h);if(empty)return;
        for(int k=0;k<5;k++){
            std::array<int,15> a,b;
            for(int i=0;i<15;i++){a[i]=dist[k][i].first;b[i]=dist[k][i].second;}
            restrict(a,b);if(empty)return;
            for(int i=0;i<15;i++)dist[k][i]={a[i],b[i]};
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
    std::vector<Primitive> corners;std::array<std::map<Slope,Interval>,8> estimates;
    bool direct(Slope f,Slope g){
        if(corners.empty())for(int bits=0;bits<8;bits++){
            std::array<int,5> r{0,0,0,0,scale};
            for(int i=0;i<3;i++)r[i+1]=(bits&(1<<i))?hi[i]:lo[i];
            corners.emplace_back(r,l,h);
        }
        for(int bits=0;bits<8;bits++){
            auto get=[&](Slope z){auto& table=estimates[bits];auto it=table.find(z);
                if(it==table.end())it=table.emplace(z,corners[bits].enclosure(z.first,z.second,l,h)).first;
                return it->second;};
            if(get(f).lo<get(g).hi)return false;
        }
        return true;
    }
    using Candidate=std::array<int,5>; // a,b,c,e,f. The virtual height at a uses the tangent at b.
    std::vector<Candidate> hiddenCandidates(){
        std::array<long double,15> x{},G{},J{};for(int j=0;j<15;j++)x[j]=(l[j]+h[j])/(2.L*scale);
        std::array<long double,6> poly{};poly[0]=1;int n=0;
        for(int r:pat.anchor){
            for(int j=n+1;j>=0;j--)poly[j]=(j?poly[j-1]:0)-x[r]*poly[j];n++;
        }
        for(int j=0;j<15;j++){
            for(int k=5;k>=0;k--){G[j]=G[j]*x[j]+poly[k]/(k+1);J[j]=J[j]*x[j]+poly[k]/((k+1)*(k+2));}
            G[j]*=x[j];J[j]*=x[j]*x[j];
        }
        auto slope=[&](Slope v){auto[e,f]=v;return x[f]-x[e]<1e-14L?G[e]:(J[f]-J[e])/(x[f]-x[e]);};
        Slope below=pat.less[0],above=pat.more[0];
        for(auto v:pat.less)if(slope(v)>slope(below))below=v;
        for(auto v:pat.more)if(slope(v)<slope(above))above=v;
        using Item=std::pair<long double,Candidate>;std::array<Item,4> found;found.fill({1e20L,{}});
        for(int i=0;i<14;i++){
            int q=(pat.qmask>>i)&1,sg=q?1:-1;
            if(q==((pat.qmask>>(i+1))&1) || q==((pat.pmask>>i)&1) || q==((pat.pmask>>(i+1))&1))continue;
            for(int a:{i,i+1}){int b=2*i+1-a;
                for(int c=0;c<15;c++)if(c!=a && ((pat.pmask>>c)&1)!=q){
                    Slope v=(sg*(a-c)>0)?below:above;
                    long double val=sg*(J[b]-J[c]+(x[a]-x[b])*G[b]-(x[a]-x[c])*slope(v));
                    if(val>1e-20L)continue;
                    Item t{val,{a,b,c,v.first,v.second}};for(auto& it:found)if(t<it)std::swap(t,it);
                }
            }
        }
        std::vector<Candidate> ans;for(auto& e:found)if(e.first<=1e-20L)ans.push_back(e.second);return ans;
    }
    bool hidden(Candidate op){
        int a=op[0],b=op[1],c=op[2],e=op[3],f=op[4],sg=((pat.qmask>>std::min(a,b))&1)?1:-1;
        if(corners.empty())for(int bits=0;bits<8;bits++){
            std::array<int,5> r{0,0,0,0,scale};for(int k=0;k<3;k++)r[k+1]=(bits&(1<<k))?hi[k]:lo[k];corners.emplace_back(r,l,h);
        }
        auto subtract=[](Interval a,Interval b){return Interval{a.lo-b.hi,a.hi-b.lo};};
        for(int bits=0;bits<8;bits++){
            auto get=[&](int i,int j){Slope z=std::minmax(i,j);auto& table=estimates[bits];auto it=table.find(z);
                if(it==table.end())it=table.emplace(z,corners[bits].enclosure(z.first,z.second,l,h)).first;return it->second;};
            Interval bc=get(b,c),bb=get(b,b),ef=get(e,f);
            auto first=times(delta(b,c),subtract(bc,ef)),second=times(delta(a,b),subtract(bb,ef));
            auto alt1=times(delta(b,c),subtract(bc,bb)),alt2=times(delta(a,c),subtract(bb,ef));
            if(sg>0){if(std::min(first.hi+second.hi,alt1.hi+alt2.hi)>0)return false;}
            else if(std::max(first.lo+second.lo,alt1.lo+alt2.lo)<0)return false;
        }
        return true;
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

using LinearRow=std::array<int,4>;using Tag=std::tuple<std::string,unsigned,unsigned>;
std::map<Tag,std::vector<LinearRow>> restrictions;const std::vector<LinearRow>* activeRows;
void readRows(const char* fn){
    std::ifstream in(fn);std::string t;unsigned q,p;int n;
    while(in>>t>>q>>p>>n){auto& v=restrictions[{t,q,p}];for(int i=0;i<n;i++){LinearRow a;
        if(!(in>>a[0]>>a[1]>>a[2]>>a[3]))throw std::runtime_error("incomplete halfspace");v.push_back(a);}}
}

bool narrow(Three& l,Three& h){
    for(int pass=0;pass<3;pass++){
        Three a=l,b=h;
        for(auto& row:*activeRows){
            int best=0;for(int j=0;j<3;j++)best+=std::max(row[j]*l[j],row[j]*h[j]);
            if(best<row[3])return false;
            for(int j=0;j<3;j++)if(row[j]){
                int coeff=std::abs(row[j]);int distance=(best-row[3]+coeff-1)/coeff;
                if(row[j]>0)l[j]=std::max(l[j],h[j]-distance);else h[j]=std::min(h[j],l[j]+distance);
            }
        }
        for(int j=1;j<3;j++)l[j]=std::max(l[j],l[j-1]);
        for(int j=2;j>0;j--)h[j-1]=std::min(h[j-1],h[j]);
        for(int j=0;j<3;j++)if(l[j]>h[j])return false;
        if(l==a && h==b)break;
    }
    return true;
}
struct Solver{
    const Slice& s;int visited=0,budget,depth;std::vector<std::array<int,6>> proof;
    bool solve(Three lo,Three hi,int k){
        if(++visited>budget)return false;
        if(!narrow(lo,hi)){proof.push_back({5});return true;}
        Box box(s,lo,hi);
        if(box.empty){proof.push_back({1});return true;}
        for(auto [f,g]:box.nominate()){
            if(box.direct(f,g)){proof.push_back({3,f.first,f.second,g.first,g.second});return true;}
            if(!box.refutes(f,g))continue;
            proof.push_back({2,f.first,f.second,g.first,g.second});return true;
        }
        for(auto v:box.hiddenCandidates())if(box.hidden(v)){
            proof.push_back({4,v[0],v[1],v[2],v[3],v[4]});return true;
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
    read_dist(argv[6]);readRows(argv[5]);while(in>>t>>q>>p){activeRows=&restrictions.at({t,q,p});activeD=&bound_table.at({t,q,p});
        Slice s(t,q,p);Solver solver{s,0,std::stoi(argv[3]),std::stoi(argv[4]),{}};
        if(!solver.solve({0,0,0},{scale,scale,scale},0))continue;
        proof<<t<<" "<<q<<" "<<p<<" "<<solver.proof.size()<<"\n";
        for(auto r:solver.proof){
            proof<<r[0];for(int i=1;i<=(r[0]==0?2:(r[0]==1||r[0]==5)?0:r[0]==4?5:4);i++)proof<<" "<<r[i];proof<<"\n";
        }
        proof.flush();
    }
}
