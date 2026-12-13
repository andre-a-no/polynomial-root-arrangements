// Five nearby critical roots: bounds uniform in the distance to the external root.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using I=__int128_t;
constexpr int S=SIZELOC,Dim=S-2,M=S*(S+1)/2,G=S==5?4096:2048;
int A,B,K;
using Pos=std::array<int,Dim>;
struct Br{int l,h;};
using Layers=std::array<Br,M>;
void insist(bool v){if(!v)throw std::runtime_error("invalid cluster certificate input");}
constexpr int offset(int d){return d*(2*S+1-d)/2;}
bool audit=false;
std::map<std::pair<Pos,bool>,Layers> cache;
int choose(int n,int k){int a=1;for(int j=1;j<=k;j++)a=a*(n+1-j)/j;return a;}
Layers bounds(Pos x,bool farFinite){
    auto key=std::make_pair(x,farFinite);auto old=cache.find(key);if(old!=cache.end())return old->second;
    std::vector<int> r;
    int first=farFinite?0:A;
    if(!farFinite)r.insert(r.end(),A,(1-K)*G);
    r.push_back(0);for(int u:x)r.push_back(u);r.push_back(G);
    if(farFinite)r.insert(r.end(),B,K*G);
    int n=r.size();
    std::array<I,7> poly{};poly[0]=1;
    if(audit)for(int j=0;j<n;j++){for(int k=j+1;k>0;k--)poly[k]=poly[k-1]-r[j]*poly[k];poly[0]*=-r[j];}
    std::map<int,std::array<int,7>> stored;
    auto rank=[&](int arg,int d){
        auto it=stored.find(arg);
        if(it==stored.end()){
            std::array<I,7> t{};
            if(!audit){t[0]=1;for(int j=0;j<n;j++){
                for(int k=j+1;k>0;k--)t[k]=t[k]*(arg-r[j])+t[k-1];
                t[0]*=arg-r[j];
            }}else{
                for(int k=0;k<=n;k++){I v=0;for(int j=n;j>=k;j--)v=v*arg+poly[j]*choose(j,k);t[k]=v;}
            }
            std::array<int,7> signs{};for(int k=0;k<=n;k++)signs[k]=(t[k]>0)-(t[k]<0);
            it=stored.emplace(arg,signs).first;
        }
        int last=0,z=0,changes=0;
        for(int k=d;k<=n;k++){int s=it->second[k];if(!s){if(!last)z++;}else{changes+=last*s<0;last=s;}}
        return std::pair<int,int>{n-d-changes-z,n-d-changes};
    };
    Layers out{};for(int j=0;j<S;j++)out[j]={r[first+j],r[first+j]};
    for(int d=1;d<S;d++)for(int k=0;k<S-d;k++){
        int a=out[offset(d-1)+k].l,b=out[offset(d-1)+k+1].h;
        while(b-a>1){int m=(a+b)/2;auto [lt,le]=rank(m,d);
            if(lt>k+first)b=m;else if(le<=k+first)a=m;else{a=b=m;break;}}
        for(int t:{a,b}){auto [lt,le]=rank(t,d);if(lt<=k+first&&k+first<le){a=b=t;break;}}
        out[offset(d)+k]={a,b};
    }
    if(cache.size()>15000)cache.clear();cache.emplace(key,out);return out;
}
struct Record{std::string word;unsigned mask;};
struct Test{
    std::array<int,M> labels;std::array<int,S> critical;std::vector<Record> words;
    std::vector<bool> open;long long nodes=0,cap;int depth;
    Test(std::string t,std::vector<Record> w,int d,long long c):words(std::move(w)),open(words.size()),cap(c),depth(d){
        std::array<int,S> used{};insist(t.size()==M);
        for(int i=0;i<M;i++){int j=t[i]-'0';insist(0<=j&&j<S&&used[j]<S-j);if(!j)critical[used[0]]=i;labels[i]=offset(j)+used[j]++;}
    }
    struct Interval{I lo,hi;};
    void visit(Pos l,Pos h,const std::vector<int>& ids,int level){
        if(std::none_of(ids.begin(),ids.end(),[&](int i){return !open[i];}))return;
        if(cap&&nodes>=cap){for(int i:ids)open[i]=true;return;}nodes++;
        auto A=bounds(l,true),B=bounds(h,false);
        std::array<int,M> low,high;
        for(int i=0;i<M;i++){low[i]=A[labels[i]].l;high[i]=B[labels[i]].h;}
        for(int i=1;i<M;i++)low[i]=std::max(low[i],low[i-1]);
        for(int i=M-2;i>=0;i--)high[i]=std::min(high[i],high[i+1]);
        for(int i=0;i<M;i++)if(low[i]>high[i]||(i&&low[i-1]>=high[i]))return;
        std::array<std::array<Interval,M>,M> values;std::array<unsigned,M> calculated{};
        auto area=[&](int a,int b){
            if(calculated[a]&(1u<<b))return values[a][b];calculated[a]|=1u<<b;
            std::array<int,6> al,ah,bl,bh;bool neg=::B%2;
            for(int j=0;j<S;j++){
                int k=critical[j];insist(k<=a||k>=b);bool right=k<=a;
                if(!right)neg=!neg;
                auto dist=[&](int i)->Br{if(i==k)return {0,0};
                    return right?Br{std::max(0,low[i]-high[k]),high[i]-low[k]}:Br{std::max(0,low[k]-high[i]),high[k]-low[i]};};
                auto u=dist(a),v=dist(b);al[j]=u.l;ah[j]=u.h;bl[j]=v.l;bh[j]=v.h;
            }
            for(int j=S;j<6;j++){
                bool left=j<S+::A;
                al[j]=left?(K-1)*G+low[a]:K*G-high[a];
                bl[j]=left?(K-1)*G+low[b]:K*G-high[b];
                ah[j]=bh[j]=K*G;
            }
            I lo=0,hi=0;
            if(!audit){
                std::array<I,7> u{},v{};u[0]=v[0]=1;
                for(int k=0;k<6;k++)for(int j=k+1;j>=0;j--){
                    u[j]=u[j]*al[k]+(j?u[j-1]*bl[k]:0);v[j]=v[j]*ah[k]+(j?v[j-1]*bh[k]:0);}
                int wt[]={60,10,4,3,4,10,60};for(int j=0;j<7;j++){lo+=wt[j]*u[j];hi+=wt[j]*v[j];}
            }else{
                int wt[]={41,216,27,272,27,216,41};
                for(int n=0;n<7;n++){I u=1,v=1;
                    for(int j=0;j<6;j++){u*=(6-n)*al[j]+n*bl[j];v*=(6-n)*ah[j]+n*bh[j];}
                    lo+=wt[n]*u;hi+=wt[n]*v;}
                insist(lo%93312==0&&hi%93312==0);lo/=93312;hi/=93312;
            }
            lo*=std::max(0,low[b]-high[a]);hi*=high[b]-low[a];
            return values[a][b]=neg?Interval{-hi,-lo}:Interval{lo,hi};
        };
        std::array<unsigned,M> checked{},noUp{},noDown{};
        auto incompatible=[&](unsigned m){
            for(int i=0;i<M-1;i++){
                bool pos=m&(1u<<i);unsigned later=(pos?~m:m)&((1u<<M)-1)&~((1u<<(i+1))-1);
                if(later&(pos?noDown[i]:noUp[i]))return true;
                for(unsigned bits=later&~checked[i];bits;bits&=bits-1){
                    int j=__builtin_ctz(bits);unsigned bit=1u<<j;checked[i]|=bit;
                    I lo=0,hi=0;int a=i;
                    for(int c:critical)if(i<c&&c<j){auto z=area(a,c);lo+=z.lo;hi+=z.hi;a=c;}
                    if(a==i)continue;auto z=area(a,j);lo+=z.lo;hi+=z.hi;
                    if(hi<=0)noUp[i]|=bit;if(lo>=0)noDown[i]|=bit;
                    if(bit&(pos?noDown[i]:noUp[i]))return true;
                }
            }return false;
        };
        std::vector<int> alive;for(int id:ids)if(!open[id]&&!incompatible(words[id].mask))alive.push_back(id);
        if(alive.empty())return;
        int k=0;for(int i=1;i<Dim;i++)if(h[i]-l[i]>h[k]-l[k])k=i;
        if(level==depth||h[k]-l[k]<=1){for(int i:alive)open[i]=true;return;}
        Pos b=h,a=l;int mid=(l[k]+h[k])/2;b[k]=a[k]=mid;
        for(int j=k+1;j<Dim;j++)a[j]=std::max(a[j],a[j-1]);
        for(int j=k-1;j>=0;j--)b[j]=std::min(b[j],b[j+1]);
        if(audit){visit(a,h,alive,level+1);visit(l,b,alive,level+1);}else{visit(l,b,alive,level+1);visit(a,h,alive,level+1);}
    }
};
int main(int argc,char**argv){
    insist(argc==8);A=std::stoi(argv[6]);B=6-S-A;K=std::stoi(argv[7]);insist(A>=0&&B>=0&&K>=2&&K<=32);audit=std::string(argv[4])=="audit";
    std::ifstream in(argv[1]);std::ofstream out(argv[3]);insist(in.good()&&out.good());
    std::map<std::string,std::vector<Record>> by;std::string tail,w;unsigned mask;
    while(in>>tail>>w>>mask){insist(tail.size()==M&&mask<(1u<<M));by[tail].push_back({w,mask});}
    for(auto &e:by){Test t(e.first,e.second,std::stoi(argv[2]),std::stoll(argv[5]));
        std::vector<int> ids;for(int i=0;i<(int)e.second.size();i++)ids.push_back(i);Pos l{},h;h.fill(G);t.visit(l,h,ids,0);
        int n=0;for(int i:ids)if(!t.open[i]){out<<t.words[i].word<<"\n";n++;}out.flush();
        std::cerr<<e.first<<" "<<ids.size()<<" "<<n<<" "<<t.nodes<<"\n";
    }
}
