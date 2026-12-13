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


std::vector<std::array<long long,5>> extraShape;
void readShape(const char* root){
    std::ifstream fi(std::string(root)+".s");std::array<long long,5> row;
    while(fi>>row[0]>>row[1]>>row[2]>>row[3]>>row[4])extraShape.push_back(row);
}
template<class Range> bool shapeReject(const std::string& tail,const Range& low,const Range& high){
    std::array<int,5> idx;int n=0;for(int i=0;i<21;i++)if(tail[i]=='1')idx[n++]=i;
    for(const auto& row:extraShape){long long mx=0;for(int k=0;k<5;k++)mx+=row[k]*(row[k]>0?high[idx[k]]:low[idx[k]]);
        if(mx<0)return true;}return false;
}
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

constexpr int smallStart(int d){return d*(11-d)/2;}
struct ReducedGeometry {
    std::map<std::array<int,5>,std::array<Bracket,15>> cache;
    std::array<Bracket,15> compute(const std::array<int,5>& r) {
        std::array<Bracket,15> roots{};
        for(int i=0;i<5;i++) roots[i]={r[i],r[i]};
        std::array<I,6> poly{}; poly[0]=1;
        if(audit)for(int j=0;j<5;j++){
            for(int k=j+1;k>0;k--)poly[k]=poly[k-1]-r[j]*poly[k];
            poly[0]*=-r[j];
        }
        // Signs of the Taylor coefficients of Q(x+t) count roots of Q^(d)
        // to the right of x, with exact handling of multiplicities at x.
        std::unordered_map<int,std::array<signed char,6>> signcache;
        auto counts=[&](int x,int d){
            auto it=signcache.find(x);
            if(it==signcache.end()){
                std::array<I,6> a{};
                if(!audit){
                    a[0]=1;
                    for(int j=0;j<5;j++){
                        int z=x-r[j];
                        for(int k=j+1;k>0;k--)a[k]=a[k]*z+a[k-1];
                        a[0]*=z;
                    }
                } else {
                    // Independent Taylor shift by generalized Horner recursion.
                    a[0]=poly[5];
                    for(int j=4;j>=0;j--){
                        for(int k=5-j;k>0;k--)a[k]=a[k]*x+a[k-1];
                        a[0]=a[0]*x+poly[j];
                    }
                }
                std::array<signed char,6> signs{};
                for(int j=0;j<=5;j++)signs[j]=(a[j]>0)-(a[j]<0);
                it=signcache.emplace(x,signs).first;
            }
            int prev=0,changes=0,mult=0;
            for(int j=d;j<=5;j++){
                int s=it->second[j];
                if(!s){if(!prev)mult++;continue;}
                if(prev && s!=prev)changes++;
                prev=s;
            }
            return std::pair<int,int>(5-d-changes-mult,5-d-changes);
        };
        for(int d=1;d<=4;d++)for(int k=0;k<5-d;k++){
            int l=roots[smallStart(d-1)+k].lo,h=roots[smallStart(d-1)+k+1].hi;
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
            roots[smallStart(d)+k]={l,h};
        }
        return roots;
    }
    std::array<Bracket,15> get(const std::array<int,5>&r){
        auto it=cache.find(r);if(it!=cache.end())return it->second;
        if(cache.size()>=40000)cache.clear();
        auto a=compute(r);cache.emplace(r,a);return a;
    }
};

ReducedGeometry reduced;
struct Word{std::string original;unsigned mask;std::array<int,9> clips{};};
struct Pair{int a,b;Bits plus,minus;std::vector<int> parts;};
struct Segment{int a,b;};
int aCut=0,bCut=0,topFour=N,lowOne=0;
struct LinearCut {std::array<int,4> coeff;int rhs;};
std::vector<LinearCut> projected;
int floorQuot(int a,int b){return a>=0?a/b:-((-a+b-1)/b);}
bool contractLinear(Corner &l,Corner &h){
    for(int pass=0;pass<3;pass++){
        Corner oldL=l,oldH=h;
        for(const auto& row:projected){
            int best=0;
            for(int i=0;i<4;i++)best+=row.coeff[i]*(row.coeff[i]>0?h[i+1]:l[i+1]);
            if(best<row.rhs)return false;
            for(int i=0;i<4;i++){
                int a=row.coeff[i];if(!a)continue;
                int slack=best-row.rhs;
                if(a>0)l[i+1]=std::max(l[i+1],h[i+1]+floorQuot(-slack,a));
                else h[i+1]=std::min(h[i+1],l[i+1]-floorQuot(-slack,-a));
            }
        }
        for(int i=1;i<=4;i++)l[i]=std::max(l[i],l[i-1]);
        for(int i=4;i>=1;i--)h[i]=std::min(h[i],h[i+1]);
        for(int i=1;i<=4;i++)if(l[i]>h[i])return false;
        if(l==oldL && h==oldH)break;
    }
    return true;
}
struct Ratio {int n,d;};
Ratio clipped(int n,int d,bool high){
    if(d<=0)return {high?1:0,1};
    return {std::max(0,std::min(d,n)),d};
}
struct Factor {std::array<Ratio,2> range;int kind;};
std::array<int,2> integralSigns(const std::array<int,M>&l,const std::array<int,M>&u,
                                const std::vector<int>&critical,int a,int b){
    std::array<Factor,6> factors{};
    int internal=0,right=0;unsigned vmin=0,vmax=0,variable=0;
    for(int j=0;j<6;j++){
        int c=critical[j];auto &f=factors[j];
        if(c<=a){
            f.kind=0;
            f.range=c==a?std::array<Ratio,2>{Ratio{1,1},Ratio{1,1}}:std::array<Ratio,2>{
                clipped(l[b]-u[a],l[b]-l[c],false),clipped(u[b]-l[a],u[b]-u[c],true)};
            vmax|=1u<<j;
        }else if(c>=b){
            right++;f.kind=2;
            f.range=c==b?std::array<Ratio,2>{Ratio{1,1},Ratio{1,1}}:std::array<Ratio,2>{
                clipped(l[b]-u[a],u[c]-u[a],false),clipped(u[b]-l[a],l[c]-l[a],true)};
            vmin|=1u<<j;
        }else{
            internal++;f.kind=1;
            f.range={clipped(l[c]-u[a],u[b]-u[a],false),clipped(u[c]-l[a],l[b]-l[a],true)};
            vmin|=1u<<j;
        }
        if((long long)f.range[0].n*f.range[1].d!=(long long)f.range[1].n*f.range[0].d)variable|=1u<<j;
    }
    auto sign=[&](unsigned corner){
        std::array<I,7> basis{};basis[0]=1;
        for(int j=0;j<6;j++){
            const auto&f=factors[j];auto [n,d]=f.range[(corner>>j)&1];
            int x,y;
            if(f.kind==0){x=d-n;y=d;}else if(f.kind==1){x=-n;y=d-n;}else{x=d;y=d-n;}
            for(int k=j+1;k>=0;k--)basis[k]=basis[k]*x+(k?basis[k-1]*y:0);
        }
        constexpr int mult[]={60,10,4,3,4,10,60};I total=0;for(int k=0;k<7;k++)total+=mult[k]*basis[k];
        return ((total>0)-(total<0))*(right%2?-1:1);
    };
    int x=sign(vmin),y=sign(vmax);std::array<int,2> result{std::min(x,y),std::max(x,y)};
    if(internal==1)return result;
    for(unsigned c=variable;;c=(c-1)&variable){
        if(result[0]<0&&result[1]>0)break;
        int s=sign(c);result[0]=std::min(result[0],s);result[1]=std::max(result[1],s);
        if(!c)break;
    }
    return result;
}
struct Family{
    std::string tail;
    std::vector<Word> words;
    std::array<int,M> ids{};
    std::vector<int> critical;
    std::vector<Pair> pairs;
    std::vector<Segment> segs;
    struct Guard{int start,end,ratio;Bits affected;};
    std::vector<Guard> guards;
    Bits escaped;
    long long nodes=0,localNodes=0;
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
        int q=0;
        for(int s=3;s<=5;s++)for(int a=0;a+s<=6;a++,q++){
            for(int k: {2,4,8,16,32}){
                Bits mask(escaped.size());bool any=false;
                for(size_t i=0;i<words.size();i++)if(words[i].clips[q]==k){
                    mask[i/64]|=U(1)<<(i%64);any=true;
                }
                if(any)guards.push_back({a,a+s-1,k,std::move(mask)});
            }
        }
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
    using Relative=std::array<std::array<Bracket,M>,6>;
    Area integral(const Relative& rel,const Segment&s,const std::array<int,M>& l,const std::array<int,M>& u)const{
        int a=s.a,b=s.b;
        std::array<int,6> al{},au{},bl{},bu{};
        bool neg=false;
        for(int k=0;k<6;k++){
            int j=critical[k];bool pos=j<=a;
            if(!pos)neg=!neg;
            auto off=[&](int x){
                if(j==x)return Bracket{0,0};
                if(pos)return Bracket{std::max(0,rel[k][x].lo),rel[k][x].hi};
                return Bracket{std::max(0,-rel[k][x].hi),-rel[k][x].lo};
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
        int minWidth=std::max(0,l[b]-u[a]),maxWidth=u[b]-l[a];
        for(int k=0;k<6;k++){minWidth=std::max(minWidth,rel[k][b].lo-rel[k][a].hi);maxWidth=std::min(maxWidth,rel[k][b].hi-rel[k][a].lo);}
        low*=minWidth; high*=maxWidth;
        return neg?Area{-high,-low}:Area{low,high};
    }
// Corner interpolation holds with the two marker positions fixed.
void prune_by_vertices(const Corner& lower,const Corner& upper,
                       const std::array<int,M>& l,const std::array<int,M>& u,Bits& active) const {
    struct Test { const Pair* pair; bool noRise,noFall; };
    std::vector<Test> tests;
    for(const Pair& p:pairs){
        bool up=false,down=false;
        for(size_t k=0;k<active.size();k++){
            up|=bool(active[k]&p.plus[k]);down|=bool(active[k]&p.minus[k]);
        }
        if(up||down)tests.push_back({&p,up,down});
    }
    for(unsigned corner=0;corner<16&&!tests.empty();corner++){
        Corner roots=lower;
        for(int k=0;k<4;k++)if(corner&(1u<<k))roots[k+1]=upper[k+1];
        // Coefficients of the primitive times 420, with primitive(0)=0.
        std::array<I,7> c{}; c[0]=1;
        for(int j=0;j<6;j++){
            for(int k=j+1;k>0;k--)c[k]=c[k-1]-roots[j]*c[k];
            c[0]*=-roots[j];
        }
        for(int j=0;j<=6;j++)c[j]*=420/(j+1);
        auto primitive=[&](int t){
            I v=c[6];for(int j=5;j>=1;j--)v=v*t+c[j];return v*t*t;
        };
        std::array<I,6> atRoot;
        for(int k=0;k<6;k++)atRoot[k]=primitive(roots[k]);
        std::array<I,M> minH,maxH;
        for(int i=0;i<M;i++){
            I ha=primitive(l[i]),hb=l[i]==u[i]?ha:primitive(u[i]);
            minH[i]=std::min(ha,hb);maxH[i]=std::max(ha,hb);
            for(int k=0;k<6;k++)if(l[i]<roots[k]&&roots[k]<u[i]){
                minH[i]=std::min(minH[i],atRoot[k]);maxH[i]=std::max(maxH[i],atRoot[k]);
            }
        }
        size_t used=0;
        for(auto test:tests){
            int a=test.pair->a,b=test.pair->b;
            test.noRise &= maxH[b]<=minH[a];
            test.noFall &= minH[b]>=maxH[a];
            if(test.noRise||test.noFall)tests[used++]=test;
        }
        tests.resize(used);
    }
    for(const auto& test:tests)for(size_t k=0;k<active.size();k++){
        if(test.noRise)active[k]&=~test.pair->plus[k];
        if(test.noFall)active[k]&=~test.pair->minus[k];
    }
}

    void visit(Corner L,Corner H,int level,Bits active){
        bool any=false;
        for(size_t i=0;i<active.size();i++){active[i]&=~escaped[i];any|=active[i]!=0;}
        if(!any)return;
        if(level%3==0 && !contractLinear(L,H))return;
        if(level<=24 && level%3==0){
            for(int round=0;round<2;round++){
                Corner nextL=L,nextH=H;
                for(int i=1;i<=4;i++){
                    std::array<int,5> left{},right{};int j=0;
                    for(int k=0;k<6;k++)if(k!=i){left[j]=L[k];right[j++]=H[k];}
                    auto floor=reduced.get(left),ceiling=reduced.get(right);
                    std::array<int,6> before{};
                    for(int pos=0;pos<critical[i];pos++)before[tail[pos]-'0']++;
                    for(int d=2;d<=5;d++){
                        int rank=before[d],size=6-d,offset=smallStart(d-1);
                        if(rank)nextL[i]=std::max(nextL[i],floor[offset+rank-1].lo);
                        if(rank<size)nextH[i]=std::min(nextH[i],ceiling[offset+rank].hi);
                    }
                }
                for(int i=1;i<=4;i++)nextL[i]=std::max(nextL[i-1],nextL[i]);
                for(int i=4;i>=1;i--)nextH[i]=std::min(nextH[i+1],nextH[i]);
                for(int i=0;i<6;i++)if(nextL[i]>nextH[i])return;
                if(L==nextL&&H==nextH)break;
                L=nextL;H=nextH;
            }
        }
        for(const Guard& test:guards){
            auto a=test.start,b=test.end,k=test.ratio;
            if(a>0 && H[a-1]>k*L[a]-(k-1)*H[b])continue;
            if(b<5 && L[b+1]<k*H[b]-(k-1)*L[a])continue;
            any=false;for(size_t i=0;i<active.size();i++){
                active[i]&=~test.affected[i];any|=active[i]!=0;
            }
            if(!any)return;
        }
        // Each surviving depth-26 box gets its own search budget.
        // On exhaustion retain every word still active in that box.
        if(level==31)localNodes=0;
        if(nodes>=3000 || (level>31 && nodeLimit && localNodes>=nodeLimit)){
            for(size_t k=0;k<active.size();k++)escaped[k]|=active[k];
            return;
        }
        nodes++;if(level>=31)localNodes++;
        for(int j=0;j<5;j++)if(L[j]>=H[j+1])return;
        auto A=geo.get(L),B=geo.get(H);
        std::array<int,M> l,u;
        for(int j=0;j<M;j++){l[j]=A[ids[j]].lo;u[j]=B[ids[j]].hi;}
        for(int j=1;j<M;j++)l[j]=std::max(l[j],l[j-1]);
        for(int j=M-2;j>=0;j--)u[j]=std::min(u[j],u[j+1]);
        for(int j=0;j<M;j++)if(l[j]>u[j] || (j && l[j-1]>=u[j]))return;
        if(shapeReject(tail,l,u))return;
        Relative rel;
        for(int k=0;k<6;k++){
            const int c=critical[k];
            for(int j=0;j<M;j++)rel[k][j]={l[j]-u[c],u[j]-l[c]};
            if(k>0 && k<5 && level%3==0){
                Corner r=L,t=H;
                for(int v=k;v<6;v++)r[v]=std::max(r[v],H[k]);
                for(int v=0;v<=k;v++)t[v]=std::min(t[v],L[k]);
                auto xmin=geo.get(r),xmax=geo.get(t);
                for(int j=0;j<M;j++){
                    auto &v=rel[k][j];v.lo=std::max(v.lo,xmin[ids[j]].lo-H[k]);
                    v.hi=std::min(v.hi,xmax[ids[j]].hi-L[k]);
                }
            }
            rel[k][c]={0,0};
            for(int j=1;j<M;j++)rel[k][j].lo=std::max(rel[k][j].lo,rel[k][j-1].lo);
            for(int j=M-2;j>=0;j--)rel[k][j].hi=std::min(rel[k][j].hi,rel[k][j+1].hi);
            for(int j=0;j<M;j++)if(rel[k][j].lo>rel[k][j].hi||(j&&rel[k][j-1].lo>=rel[k][j].hi))return;
        }
        std::array<Area,210> values{};
        std::array<bool,210> filled{};
        for(const auto &p:pairs){
            bool relevant=false;
            for(size_t j=0;j<active.size();j++)if(active[j]&(p.plus[j]|p.minus[j])){relevant=true;break;}
            if(!relevant)continue;
            I lo=0,hi=0;
            for(int n:p.parts){
                if(!filled[n]){filled[n]=true;values[n]=integral(rel,segs[n],l,u);}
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
        if(level>=5 && level%4==1){
            for(const auto &pair:pairs){
                if(pair.parts.size()>3)continue;
                bool up=false,down=false;
                for(size_t j=0;j<active.size();j++){up|=bool(active[j]&pair.plus[j]);down|=bool(active[j]&pair.minus[j]);}
                if(!up&&!down)continue;
                auto sg=integralSigns(l,u,critical,pair.a,pair.b);
                for(size_t j=0;j<active.size();j++){
                    if(sg[1]<=0)active[j]&=~pair.plus[j];
                    if(sg[0]>=0)active[j]&=~pair.minus[j];
                }
            }
            if(std::none_of(active.begin(),active.end(),[](U a){return a!=0;}))return;
        }
        if(level>=8){
            prune_by_vertices(L,H,l,u,active);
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
        visit({0,lowOne,lowOne,lowOne,std::max(aCut,lowOne),N},{0,std::min(N-bCut,topFour),topFour,topFour,topFour,N},0,all);
    }
};

int main(int argc,char**argv){
    if(argc==11){readShape(argv[10]);std::ifstream coeff(argv[10]);require(bool(coeff),"missing bounds");LinearCut v;while(coeff>>v.coeff[0]>>v.coeff[1]>>v.coeff[2]>>v.coeff[3]>>v.rhs)projected.push_back(v);aCut=std::stoi(argv[6]);topFour=std::stoi(argv[7]);lowOne=std::stoi(argv[8]);bCut=N-std::stoi(argv[9]);}
    if(argc!=11){std::cerr<<"cover PLAN DEPTH OUT search|audit\n";return 2;}
    nodeLimit=std::stoll(argv[5]);int depth=std::stoi(argv[2]);require(depth>=0 && depth<=64,"depth");
    audit=std::string(argv[4])=="audit";
    require(audit||std::string(argv[4])=="search","mode");
    std::ifstream in(argv[1]);require(bool(in),"input");std::ofstream out(argv[3]);require(bool(out),"output");
    std::string tail,w;unsigned mask;std::map<std::string,std::vector<Word>> group;
    while(in>>tail>>w>>mask){require(tail.size()==M && w.size()==28 && mask<(1u<<M),"plan row");Word row{w,mask};for(auto &k:row.clips){in>>k;require(bool(in),"rule data");}group[tail].push_back(row);}
    Geometry geo;
    for(auto &entry:group){
        Family f(entry.first,std::move(entry.second),depth,geo);f.solve();int closed=0;
        for(size_t j=0;j<f.words.size();j++)if(!(f.escaped[j/64]&(U(1)<<(j%64)))){out<<f.words[j].original<<"\n";closed++;}
        out.flush();std::cerr<<f.tail<<" "<<f.words.size()<<" "<<closed<<" "<<f.nodes<<"\n";
    }
}
