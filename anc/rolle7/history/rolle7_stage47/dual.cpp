// Simultaneous exact interval covers for strict degree-seven Rolle words.
// Build: g++ -O3 -std=c++17 cover.cpp -o cover
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using I = __int128_t;
using U = uint64_t;
constexpr int N=1<<16, M=21;
using Corner=std::array<int,6>;
using Bits=std::vector<U>;
struct Bracket{int lo,hi;};
using Layers=std::array<Bracket,M>;
struct Area{I lo=0,hi=0;};
void require(bool b,const char *s){if(!b)throw std::runtime_error(s);}
constexpr int start(int d){return d*(13-d)/2;}
bool audit=false;
long long nodeLimit=0;

struct Geometry {
    std::map<Corner,Layers> cache;
    Layers compute(const Corner& r) {
        Layers roots{};
        for(int i=0;i<6;i++) roots[i]={r[i],r[i]};
        std::array<I,7> poly{}; poly[0]=1;
        if(audit)for(int j=0;j<6;j++){
            for(int k=j+1;k>0;k--)poly[k]=poly[k-1]-r[j]*poly[k];
            poly[0]*=-r[j];
        }
        // Signs of the Taylor coefficients of Q(x+t) count roots of Q^(d)
        // to the right of x, with exact handling of multiplicities at x.
        std::unordered_map<int,std::array<signed char,7>> signcache;
        auto counts=[&](int x,int d){
            auto it=signcache.find(x);
            if(it==signcache.end()){
                std::array<I,7> a{};
                if(!audit){
                    a[0]=1;
                    for(int j=0;j<6;j++){
                        int z=x-r[j];
                        for(int k=j+1;k>0;k--)a[k]=a[k]*z+a[k-1];
                        a[0]*=z;
                    }
                } else {
                    // Independent Taylor shift by generalized Horner recursion.
                    a[0]=poly[6];
                    for(int j=5;j>=0;j--){
                        for(int k=6-j;k>0;k--)a[k]=a[k]*x+a[k-1];
                        a[0]=a[0]*x+poly[j];
                    }
                }
                std::array<signed char,7> signs{};
                for(int j=0;j<=6;j++)signs[j]=(a[j]>0)-(a[j]<0);
                it=signcache.emplace(x,signs).first;
            }
            int prev=0,changes=0,mult=0;
            for(int j=d;j<=6;j++){
                int s=it->second[j];
                if(!s){if(!prev)mult++;continue;}
                if(prev && s!=prev)changes++;
                prev=s;
            }
            return std::pair<int,int>(6-d-changes-mult,6-d-changes);
        };
        for(int d=1;d<=5;d++)for(int k=0;k<6-d;k++){
            int l=roots[start(d-1)+k].lo,h=roots[start(d-1)+k+1].hi;
            while(h-l>1){
                int x=(l+h)/2;auto [lt,le]=counts(x,d);
                if(lt<=k && k<le){l=h=x;break;}
                if(lt>k)h=x;else l=x;
            }
            if(l!=h){
                auto [a,b]=counts(l,d);
                if(a<=k && k<b)h=l;
                else {auto [c,e]=counts(h,d);if(c<=k && k<e)l=h;}
            }
            roots[start(d)+k]={l,h};
        }
        return roots;
    }
    Layers get(const Corner&r){
        auto it=cache.find(r);if(it!=cache.end())return it->second;
        if(cache.size()>=65000)cache.clear();
        auto a=compute(r);cache.emplace(r,a);return a;
    }
};

struct Word{std::string original;unsigned mask;};
struct Pair{int a,b;Bits plus,minus;std::vector<int> parts;};
struct Segment{int a,b;};
struct Family{
    std::string tail;
    std::vector<Word> words;
    std::array<int,M> ids{};
    std::vector<int> critical;
    std::vector<Pair> pairs;
    std::vector<Segment> segs;
    Bits escaped;
    long long nodes=0;
    int depth;
    Geometry &geo;
    Family(std::string t,std::vector<Word>w,int d,Geometry& g):tail(std::move(t)),words(std::move(w)),depth(d),geo(g){
        std::array<int,6> used{};
        for(int j=0;j<M;j++){
            int order=tail[j]-'0';
            require(order>=0 && order<6 && used[order]<6-order,"invalid tail");
            ids[j]=start(order)+used[order]++;
            if(!order)critical.push_back(j);
        }
        require(critical.size()==6 && critical.front()==0 && critical.back()==20,"critical anchors");
        escaped.assign((words.size()+63)/64,0);
        std::map<std::pair<int,int>,int> segmap;
        for(int len=1;len<M;len++)for(int a=0,b=len;b<M;a++,b++){
            std::vector<int> cuts;
            for(int j:critical)if(a<j && j<b)cuts.push_back(j);
            // Within one monotonic branch the word already encodes interlacing;
            // dropping comparisons can only weaken exclusion.
            if(cuts.empty())continue;
            Pair p{a,b,Bits(escaped.size()),Bits(escaped.size()),{}};
            bool any=false;
            for(size_t i=0;i<words.size();i++){
                auto m=words[i].mask;
                if(((m>>a)^(m>>b))&1){
                    (((m>>b)&1)?p.plus:p.minus)[i/64]|=U(1)<<(i%64);any=true;
                }
            }
            if(!any)continue;
            cuts.push_back(b);int prev=a;
            for(int j:cuts){
                auto key=std::make_pair(prev,j);
                if(!segmap.count(key)){segmap[key]=segs.size();segs.push_back({prev,j});}
                p.parts.push_back(segmap[key]);prev=j;
            }
            pairs.push_back(std::move(p));
        }
    }
    Area integral(const Segment&s,const std::array<int,M>& l,const std::array<int,M>& u)const{
        int a=s.a,b=s.b;
        std::array<int,6> al{},au{},bl{},bu{};
        bool neg=false;
        for(int k=0;k<6;k++){
            int j=critical[k];bool pos=j<=a;
            if(!pos)neg=!neg;
            auto off=[&](int x){
                if(j==x)return Bracket{0,0};
                if(pos)return Bracket{std::max(0,l[x]-u[j]),u[x]-l[j]};
                return Bracket{std::max(0,l[j]-u[x]),u[j]-l[x]};
            };
            auto x=off(a),y=off(b);
            require(x.lo<=x.hi && y.lo<=y.hi,"segment bounds");
            al[k]=x.lo;au[k]=x.hi;bl[k]=y.lo;bu[k]=y.hi;
        }
        I low=0,high=0;
        if(!audit){
            std::array<I,7> x{},y{};x[0]=y[0]=1;
            for(int k=0;k<6;k++)for(int j=k+1;j>=0;j--){
                x[j]=x[j]*al[k]+(j?x[j-1]*bl[k]:0);
                y[j]=y[j]*au[k]+(j?y[j-1]*bu[k]:0);
            }
            constexpr int wt[]={60,10,4,3,4,10,60};
            for(int j=0;j<=6;j++){low+=wt[j]*x[j];high+=wt[j]*y[j];}
        }else{
            // Exact 7-point closed Newton-Cotes rule, independent of the
            // Bernstein coefficient recurrence used in discovery.
            constexpr int wt[]={41,216,27,272,27,216,41};
            for(int j=0;j<=6;j++){I x=1,y=1;
                for(int k=0;k<6;k++){
                    x*=((6-j)*al[k]+j*bl[k]);y*=((6-j)*au[k]+j*bu[k]);
                }low+=wt[j]*x;high+=wt[j]*y;
            }
            constexpr int denom=2*46656;
            require(low%denom==0 && high%denom==0,"quadrature divisibility");
            low/=denom;high/=denom;
        }
        low*=std::max(0,l[b]-u[a]); high*=u[b]-l[a];
        return neg?Area{-high,-low}:Area{low,high};
    }
struct HeightBox {std::array<I,M> high,low;};
void dual(const Corner& lower,const Corner& upper,const std::array<int,M>& l,const std::array<int,M>& u,Bits& active)const {
    std::array<HeightBox,16> all;
    std::vector<int> possible;
    for(size_t i=0;i<words.size();i++)if(active[i/64]&(U(1)<<(i%64)))possible.push_back(i);
    for(int v=0;v<16;v++){
        Corner r=lower;for(int j=0;j<4;j++)if(v&(1<<j))r[j+1]=upper[j+1];
        std::array<I,7> c{};c[0]=1;
        for(int k=0;k<6;k++){for(int j=k+1;j>0;j--)c[j]=c[j-1]-r[k]*c[j];c[0]*=-r[k];}
        for(int j=0;j<7;j++)c[j]*=420/(j+1);
        auto h=[&](int arg){I z=c[6];for(int j=5;j>=1;j--)z=z*arg+c[j];return z*arg*arg;};
        std::array<I,6> at;for(int k=0;k<6;k++)at[k]=h(r[k]);
        for(int j=0;j<M;j++){
            I a=h(l[j]),b=h(u[j]);all[v].low[j]=std::min(a,b);all[v].high[j]=std::max(a,b);
            for(int k=0;k<6;k++)if(l[j]<r[k]&&r[k]<u[j]){
                all[v].low[j]=std::min(all[v].low[j],at[k]);all[v].high[j]=std::max(all[v].high[j],at[k]);
            }
        }
        possible.erase(std::remove_if(possible.begin(),possible.end(),[&](int id){
            I lowestPositive=I(1)<<124,highestNegative=-lowestPositive;
            for(int j=0;j<M;j++){
                if(words[id].mask&(1u<<j))lowestPositive=std::min(lowestPositive,all[v].high[j]);
                else highestNegative=std::max(highestNegative,all[v].low[j]);
            }
            return lowestPositive>highestNegative;
        }),possible.end());
        if(possible.empty())return;
    }
    struct Constraint {int pos,neg;unsigned allowed;};
    std::array<unsigned,M*M> supports{};std::array<bool,M*M> made{};
    auto impossible=[&](unsigned mask){
        std::vector<Constraint> eq;
        for(int a=0;a<M;a++)if(mask&(1u<<a))for(int b=0;b<M;b++)if(!(mask&(1u<<b))){
            int k=a*M+b;
            if(!made[k]){made[k]=true;for(int v=0;v<16;v++)if(all[v].high[a]>all[v].low[b])supports[k]|=1u<<v;}
            if(!supports[k])return true;
            if(supports[k]!=65535)eq.push_back({a,b,supports[k]});
        }
        for(size_t a=0;a<eq.size();a++)for(size_t b=0;b<a;b++){
            if(eq[a].allowed&eq[b].allowed)continue;
            // Each bit represents a fixed positive weight ratio, 2^k, -5 <= k <= 5.
            unsigned valid=(1u<<11)-1;
            for(int v=0;v<16&&valid;v++){
                I first=all[v].high[eq[a].pos]-all[v].low[eq[a].neg];
                I second=all[v].high[eq[b].pos]-all[v].low[eq[b].neg];
                if(first<=0&&second<=0)continue;
                for(unsigned bits=valid;bits;bits&=bits-1){
                    int j=__builtin_ctz(bits);
                    if(first*(1<<std::max(5-j,0))+second*(1<<std::max(j-5,0))>0)
                        valid&=~(1u<<j);
                }
            }
            if(valid)return true;
        }
        return false;
    };
    for(int i:possible)if(impossible(words[i].mask))active[i/64]&=~(U(1)<<(i%64));
}

    void visit(const Corner& L,const Corner& H,int level,Bits active){
        bool any=false;
        for(size_t i=0;i<active.size();i++){active[i]&=~escaped[i];any|=active[i]!=0;}
        if(!any)return;
        if(nodeLimit && nodes>=nodeLimit){
            for(size_t k=0;k<active.size();k++)escaped[k]|=active[k];
            return;
        }
        nodes++;
        for(int j=0;j<5;j++)if(L[j]>=H[j+1])return;
        auto A=geo.get(L),B=geo.get(H);
        std::array<int,M> l,u;
        for(int j=0;j<M;j++){l[j]=A[ids[j]].lo;u[j]=B[ids[j]].hi;}
        for(int j=1;j<M;j++)l[j]=std::max(l[j],l[j-1]);
        for(int j=M-2;j>=0;j--)u[j]=std::min(u[j],u[j+1]);
        for(int j=0;j<M;j++)if(l[j]>u[j] || (j && l[j-1]>=u[j]))return;
        std::array<Area,210> values{};
        std::array<bool,210> filled{};
        for(const auto &p:pairs){
            bool relevant=false;
            for(size_t j=0;j<active.size();j++)if(active[j]&(p.plus[j]|p.minus[j])){relevant=true;break;}
            if(!relevant)continue;
            I lo=0,hi=0;
            for(int n:p.parts){
                if(!filled[n]){filled[n]=true;values[n]=integral(segs[n],l,u);}
                lo+=values[n].lo;hi+=values[n].hi;
            }
            if(hi>0 && lo<0)continue;
            any=false;
            for(size_t j=0;j<active.size();j++){
                if(hi<=0)active[j]&=~p.plus[j];
                if(lo>=0)active[j]&=~p.minus[j];
                any|=active[j]!=0;
            }
            if(!any)return;
        }
        if(level>=8){
            dual(L,H,l,u,active);
            if(std::none_of(active.begin(),active.end(),[](U v){return v!=0;}))return;
        }
        int axis=1;for(int j=2;j<=4;j++)if(H[j]-L[j]>H[axis]-L[axis])axis=j;
        if(level==depth || H[axis]-L[axis]<=1){
#ifdef RECORD_SEEDS
            for(size_t i=0;i<words.size();i++)if(active[i/64]&(U(1)<<(i%64))){
                std::cout<<tail<<" "<<words[i].mask<<" "<<words[i].original;
                for(int k=1;k<=4;k++)std::cout<<" "<<L[k]<<" "<<H[k];
                std::cout<<"\n";
            }
#endif
            for(size_t j=0;j<active.size();j++)escaped[j]|=active[j];
            return;
        }
        int mid=(L[axis]+H[axis])/2;Corner lhi=H,rlo=L;
        for(int j=1;j<=axis;j++)lhi[j]=std::min(lhi[j],mid);
        for(int j=axis;j<=4;j++)rlo[j]=std::max(rlo[j],mid);
        visit(L,lhi,level+1,active);visit(rlo,H,level+1,active);
    }
    void solve(){
        Bits all(escaped.size(),~U(0));
        if(words.size()%64)all.back()=(U(1)<<(words.size()%64))-1;
        visit({0,0,0,0,0,N},{0,N,N,N,N,N},0,all);
    }
};

int main(int argc,char**argv){
    if(argc!=6){std::cerr<<"cover PLAN DEPTH OUT search|audit\n";return 2;}
    nodeLimit=std::stoll(argv[5]);int depth=std::stoi(argv[2]);require(depth>=0 && depth<=64,"depth");
    audit=std::string(argv[4])=="audit";
    require(audit||std::string(argv[4])=="search","mode");
    std::ifstream in(argv[1]);require(bool(in),"input");std::ofstream out(argv[3]);require(bool(out),"output");
    std::string tail,w;unsigned mask;std::map<std::string,std::vector<Word>> group;
    while(in>>tail>>w>>mask){require(tail.size()==M && w.size()==28 && mask<(1u<<M),"plan row");group[tail].push_back({w,mask});}
    Geometry geo;
    for(auto &entry:group){
        Family f(entry.first,std::move(entry.second),depth,geo);f.solve();int closed=0;
        for(size_t j=0;j<f.words.size();j++)if(!(f.escaped[j/64]&(U(1)<<(j%64)))){out<<f.words[j].original<<"\n";closed++;}
        out.flush();std::cerr<<f.tail<<" "<<f.words.size()<<" "<<closed<<" "<<f.nodes<<"\n";
    }
}
