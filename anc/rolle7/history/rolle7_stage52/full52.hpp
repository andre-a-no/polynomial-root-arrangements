#pragma once
#include <tuple>
#include <map>
#include <cmath>
#include <sstream>
namespace full52 {
using Z=__int128_t;
using IV=std::pair<int,int>;
using R=std::pair<Z,Z>;
using Form=std::pair<int,int>;
using Four=std::array<int,4>;
constexpr int G=65536;
struct Rule{int i,a,b,lower,upper,errL,errU;};
struct Spec{std::string word;std::vector<Rule> rule;};
std::map<std::tuple<std::string,unsigned,unsigned>,Spec> specifications;
const Spec* active=nullptr;
void read(const char* path){
    std::ifstream in(path);std::string w,t;unsigned q,p;int n;
    while(in>>t>>q>>p>>w>>n){
        auto& spec=specifications[{t,q,p}];spec.word=w;
        for(int i=0;i<n;i++){Rule r;if(!(in>>r.i>>r.a>>r.b>>r.lower>>r.upper>>r.errL>>r.errU))throw std::runtime_error("bracket data");spec.rule.push_back(r);}
    }
}
int fld(long long x){return x/G-(x%G<0);}
int cld(long long x){return -fld(-x);}
R mul(R a,R b){
    Z x=a.first*b.first,y=a.first*b.second,z=a.second*b.first,t=a.second*b.second;
    return {std::min({x,y,z,t}),std::max({x,y,z,t})};
}
struct Cell{
    using Row=std::array<IV,28>;
    Row abs;std::array<Row,5> rel;
    std::array<int,28> ps{},qs{};std::array<int,5> sindex{};bool empty=false;
    std::array<std::array<int,5>,8> roots;
    std::array<std::array<Z,7>,8> coef{};
    std::vector<Form> below,above;
    Cell(const std::array<int,15>& l,const std::array<int,15>& h,
         const std::array<std::array<IV,15>,5>& dist,std::array<int,3> lo,std::array<int,3> hi){
        const auto& w=active->word;int j=0,k=0,r0=7,r1=6;std::array<int,28> which{};
        for(int i=0;i<28;i++){
            int d=w[i]-'0';
            ps[i]=d==0?0:((r0%2)?-1:1);qs[i]=d==1?0:((r1%2)?-1:1);
            if(d==0)r0--;if(d==1)r1--;if(d==2)sindex[k++]=i;
            which[i]=d>=2?j++:-1;
        }
        auto fill=[&](Row& row,int anchor){
            int origin0=anchor<=0?0:anchor==4?G:lo[anchor-1];
            int origin1=anchor<=0?0:anchor==4?G:hi[anchor-1];
            IV outsideL{-G/2-origin1,-G/2-origin0},outsideR{3*G/2-origin1,3*G/2-origin0};
            for(int i=0;i<28;i++){
                int f=which[i];row[i]=f<0?IV{outsideL.first,outsideR.second}:anchor<0?IV{l[f],h[f]}:dist[anchor][f];
            }
            auto at=[&](int i){return i<0?outsideL:i==28?outsideR:row[i];};
            for(const Rule& r:active->rule){
                auto a=at(r.a),b=at(r.b);
                int low=fld((long long)(G-r.lower)*a.first+(long long)r.lower*b.first)-r.errL;
                int high=cld((long long)(G-r.upper)*a.second+(long long)r.upper*b.second)+r.errU;
                row[r.i].first=std::max(row[r.i].first,low);row[r.i].second=std::min(row[r.i].second,high);
            }
            for(int i=1;i<28;i++)row[i].first=std::max(row[i].first,row[i-1].first);
            for(int i=26;i>=0;i--)row[i].second=std::min(row[i].second,row[i+1].second);
            for(int i=0;i<28;i++)if(row[i].first>row[i].second||(i&&row[i-1].first>=row[i].second))empty=true;
        };
        fill(abs,-1);if(empty)return;
        for(int a=0;a<5;a++){fill(rel[a],a);if(empty)return;}
        for(int v=0;v<8;v++){
            auto& r=roots[v];r={0,0,0,0,G};for(int a=0;a<3;a++)r[a+1]=(v&(1<<a))?hi[a]:lo[a];
            std::array<Z,6> poly{};poly[0]=1;int n=0;for(int z:r){for(int j=n+1;j>=0;j--)poly[j]=(j?poly[j-1]:0)-z*poly[j];n++;}
            for(int j=0;j<6;j++)coef[v][j+1]=poly[j]*(420/(j+1));
        }
    }
    int sense(Form f)const{
        int a=f.first,b=f.second;
        if(a<0||b>=28||a>b)return 3;if(a==b)return qs[a];
        if(ps[a]==0&&ps[b]==0)return 0;
        return ps[b]==ps[a]?3:(ps[b]>ps[a]?1:-1);
    }
    bool binding(Form f,Form g)const{return f!=g&&sense(f)<=0&&(sense(g)==0||sense(g)==1);}
    R difference(int a,int b)const{
        if(a==b)return {0,0};int l=abs[a].first-abs[b].second,h=abs[a].second-abs[b].first;
        for(const auto& row:rel){l=std::max(l,row[a].first-row[b].second);h=std::min(h,row[a].second-row[b].first);}
        if(a<b)h=std::min(h,0);else l=std::max(l,0);return {l,h};
    }
    std::map<std::array<int,3>,R> moments;
    R moment(int a,int b,int c){
        std::array<int,3> key{a,b,c};std::sort(key.begin(),key.end());auto it=moments.find(key);if(it!=moments.end())return it->second;
        R old[6][6]{};old[0][0]={1,1};
        for(int k=0;k<5;k++){
            R next[6][6]{};
            for(int i=0;i<=k;i++)for(int j=0;j<=k-i;j++)for(int t=0;t<3;t++){
                IV v=rel[k][key[t]];auto w=mul(old[i][j],{v.first,v.second});auto& q=next[i+(t==0)][j+(t==1)];q.first+=w.first;q.second+=w.second;
            }
            for(int i=0;i<6;i++)for(int j=0;j<6;j++)old[i][j]=next[i][j];
        }
        constexpr int fac[]={1,1,2,6,24,120};R s{};
        for(int i=0;i<=5;i++)for(int j=0;j<=5-i;j++){
            int w=fac[i]*fac[j]*fac[5-i-j];s.first+=w*old[i][j].first;s.second+=w*old[i][j].second;
        }return moments[key]=s;
    }
    bool path(Form f,Form g){
        bool strict=sense(f)!=0||sense(g)!=0;
        for(int i=0;i<2;i++,std::swap(f.first,f.second))for(int j=0;j<2;j++,std::swap(g.first,g.second)){
            int a=f.first,b=f.second,c=g.first,d=g.second;Z low=0;
            if(a!=c)low+=mul(difference(a,c),moment(a,b,c)).first;
            if(b!=d)low+=mul(difference(b,d),moment(b,c,d)).first;
            if(strict?low>=0:low>0)return true;
        }return false;
    }
    Z qeval(int v,int x)const{Z y=0;for(int k=6;k>0;k--)y=(y+coef[v][k])*x;return y;}
    R mean(int v,Form pair)const{
        auto a=abs[pair.first],b=abs[pair.second];
        constexpr int w[]={41,216,27,272,27,216,41};R s{};
        for(int j=0;j<7;j++){
            int L=(6-j)*a.first+j*b.first,H=(6-j)*a.second+j*b.second;
            int x=L/6-(L%6<0),y=H/6+(H%6>0);
            Z q=qeval(v,x),p=qeval(v,y),lo=std::min(q,p),hi=std::max(q,p);
            for(int z:roots[v])if(z>x&&z<y){Z m=qeval(v,z);lo=std::min(lo,m);hi=std::max(hi,m);}
            s.first+=lo*w[j];s.second+=hi*w[j];
        }return s;
    }
    bool direct(Form f,Form g){
        bool strict=sense(f)!=0||sense(g)!=0;
        for(int v=0;v<8;v++){auto a=mean(v,f),b=mean(v,g);
            if(strict?a.first<b.second:a.first<=b.second)return false;
        }return true;
    }
    std::vector<std::pair<Form,Form>> candidates(){
        using T=long double;std::array<T,28>x{},J{},Q{};std::array<T,6> c{};c[0]=1;int n=0;
        for(int i=0;i<28;i++)x[i]=(abs[i].first+abs[i].second)/(2.L*G);
        // A centered expansion avoids cancellation near coincident root clusters.
        T center=x[sindex[2]];
        for(int i:sindex){T z=x[i]-center;for(int j=n+1;j>=0;j--)c[j]=(j?c[j-1]:0)-z*c[j];n++;}
        for(int i=0;i<28;i++){T z=x[i]-center;for(int j=5;j>=0;j--){J[i]=J[i]*z+c[j]/((j+1)*(j+2));Q[i]=Q[i]*z+c[j]/(j+1);}J[i]*=z*z;Q[i]*=z;}
        using Item=std::pair<T,Form>;std::array<Item,3> lo,hi;lo.fill({-1e50L,{0,0}});hi=lo;
        auto put=[](auto& arr,Item a){for(auto& b:arr)if(a>b)std::swap(a,b);};
        for(int i=0;i<28;i++)for(int j=i;j<28;j++){
            int s=sense({i,j});if(s==3)continue;
            T val=x[j]-x[i]<1e-14L?Q[i]:(J[j]-J[i])/(x[j]-x[i]);
            if(s<=0)put(lo,{val,{i,j}});if(s>=0)put(hi,{-val,{i,j}});
        }
        std::vector<std::pair<Form,Form>> out;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(lo[i].second!=hi[j].second&&lo[i].first+hi[j].first>=-1e-18L)out.emplace_back(lo[i].second,hi[j].second);
        return out;
    }
};
}
