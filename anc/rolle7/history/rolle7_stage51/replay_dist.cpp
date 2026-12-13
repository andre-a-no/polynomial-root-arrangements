#define main stage49_discovery_main
#include "average49.cpp"
#undef main

#include <set>
using Big=__int128_t;
using IntervalB=std::pair<Big,Big>;
using Frame=std::array<int,5>;

using LinearRow=std::array<int,4>;using Tag=std::tuple<std::string,unsigned,unsigned>;
std::map<Tag,std::vector<LinearRow>> restrictions;const std::vector<LinearRow>* activeRows;
void readRows(const char* fn){
    std::ifstream in(fn);std::string t;unsigned q,p;int n;
    while(in>>t>>q>>p>>n){auto& v=restrictions[{t,q,p}];for(int i=0;i<n;i++){LinearRow a;
        if(!(in>>a[0]>>a[1]>>a[2]>>a[3]))throw std::runtime_error("incomplete halfspace");v.push_back(a);}}
}

bool tighten(Frame& l,Frame& h){
    for(int round=0;round<3;round++){
        Frame lastL=l,lastH=h;
        for(const auto& row:*activeRows){
            std::array<int,3> term{};int best=0;
            for(int j=0;j<3;j++){term[j]=row[j]*(row[j]<0?l[j+1]:h[j+1]);best+=term[j];}
            if(best<row[3])return false;
            for(int j=0;j<3;j++)if(row[j]){
                int need=row[3]-(best-term[j]);int bound=need/row[j];
                if(need%row[j]<0)bound+=(row[j]>0?-1:1);
                if(row[j]>0)l[j+1]=std::max(l[j+1],bound);else h[j+1]=std::min(h[j+1],bound);
            }
        }
        for(int j=1;j<4;j++)l[j]=std::max(l[j-1],l[j]);
        for(int j=3;j>0;j--)h[j]=std::min(h[j+1],h[j]);
        for(int j=1;j<4;j++)if(l[j]>h[j])return false;
        if(l==lastL&&h==lastH)break;
    }
    return true;
}
struct PatternB{std::array<int,15> labels;std::array<int,5> anchor;int pm,qm;};
IntervalB mulB(const IntervalB& a,const IntervalB& b){
    std::array<Big,4> v{a.first*b.first,a.first*b.second,a.second*b.first,a.second*b.second};
    return {*std::min_element(v.begin(),v.end()),*std::max_element(v.begin(),v.end())};
}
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
struct LeafCheck{
    std::array<std::array<std::pair<int,int>,15>,5> rel;std::array<int,15> lo,hi;
    bool empty=false;
    LeafCheck(const PatternB& p,Frame lower,Frame upper){
        const auto a=reduced.get(lower),b=reduced.get(upper);
        for(int j=0;j<15;j++){
            lo[j]=a[p.labels[j]].lo;hi[j]=b[p.labels[j]].hi;
        }
        auto order=[&](auto& l,auto& h){
            for(int j=1;j<15;j++)l[j]=std::max(l[j-1],l[j]);
            for(int j=14;j-->0;)h[j]=std::min(h[j+1],h[j]);
            for(int j=0;j<15;j++)if(l[j]>h[j]||(j<14&&l[j]>=h[j+1]))empty=true;
        };
        order(lo,hi);if(empty)return;
        for(int k=0;k<5;k++){
            Frame x=lower,y=upper;
            for(int j=k;j<5;j++)x[j]=std::max(x[j],upper[k]);
            for(int j=0;j<=k;j++)y[j]=std::min(y[j],lower[k]);
            auto left=reduced.get(x),right=reduced.get(y);
            const int c=p.anchor[k];std::array<int,15> l,h;
            for(int j=0;j<15;j++){
                l[j]=std::max(lo[j]-hi[c],left[p.labels[j]].lo-upper[k]);
                h[j]=std::min(hi[j]-lo[c],right[p.labels[j]].hi-lower[k]);
                if(j==c)l[j]=h[j]=0;
            }
            order(l,h);if(empty)return;
            for(int j=0;j<15;j++)rel[k][j]={l[j],h[j]};
        }
        // Difference constraints are edges whose path lengths give upper bounds.
        // Four sweeps use the source row order for identical leaf enclosures.
        auto closure=[&](auto& lower,auto& upper){
            auto edges=[&](int a,int b,int d){upper[b]=std::min(upper[b],upper[a]+d);lower[a]=std::max(lower[a],lower[b]-d);};
            for(int round=0;round<4;round++){
                auto l0=lower,h0=upper;
                for(const auto& row:*activeD){auto [a,b,l,h]=row;lower[b]=std::max(lower[b],lower[a]+l);upper[b]=std::min(upper[b],upper[a]+h);edges(b,a,-l);edges(a,b,h);if(lower[a]>upper[a]||lower[b]>upper[b]){empty=true;return;}}
                for(int i=0;i<14;i++)lower[i+1]=std::max(lower[i+1],lower[i]);
                for(int i=14;i>0;i--)upper[i-1]=std::min(upper[i-1],upper[i]);
                for(int j=0;j<15;j++)if(lower[j]>upper[j]||(j<14&&lower[j]>=upper[j+1])){empty=true;return;}
                if(lower==l0&&upper==h0)return;
            }
        };
        closure(lo,hi);if(empty)return;
        for(auto& d:rel){std::array<int,15>L,H;for(int j=0;j<15;j++){L[j]=d[j].first;H[j]=d[j].second;}
            closure(L,H);if(empty)return;for(int j=0;j<15;j++)d[j]={L[j],H[j]};}
    }
    IntervalB diff(int i,int j)const{
        if(i==j)return {0,0};
        int l=std::max(lo[i]-hi[j],i>j?0:-N),h=std::min(hi[i]-lo[j],i<j?0:N);
        for(auto& d:rel){l=std::max(l,d[i].first-d[j].second);h=std::min(h,d[i].second-d[j].first);}
        return {l,h};
    }
    std::map<std::array<int,3>,IntervalB> known;
    IntervalB moment(std::array<int,3> xyz){
        std::sort(xyz.begin(),xyz.end());if(known.count(xyz))return known[xyz];
        using Key=std::array<int,3>;std::map<Key,IntervalB> terms;terms[{0,0,0}]={1,1};
        for(auto& step:rel){
            std::map<Key,IntervalB> acc;
            for(auto& [key,interval]:terms)for(int j=0;j<3;j++){
                auto next=key;next[j]++;auto [l,h]=step[xyz[j]];
                auto inc=mulB(interval,{l,h});acc[next].first+=inc.first;acc[next].second+=inc.second;
            }
            terms.swap(acc);
        }
        IntervalB result;
        for(auto& [key,v]:terms){
            int m=1;for(int e:key)for(int t=2;t<=e;t++)m*=t;
            result.first+=m*v.first;result.second+=m*v.second;
        }
        return known[xyz]=result;
    }
    bool slopeTest(int a,int b,int c,int d,Frame lframe,Frame hframe,int other=-1,int sense=0)const{
        for(int bits=0;bits<8;bits++){
            Frame r=lframe;for(int k=1;k<=3;k++)if((bits>>(k-1))&1)r[k]=hframe[k];
            // Independent coefficients from elementary symmetric sums over subsets.
            std::array<Big,8> co{};
            for(unsigned set=0;set<32;set++){
                int k=7-__builtin_popcount(set);Big coeff=420/(k*(k-1));
                for(int j=0;j<5;j++)if((set>>j)&1)coeff*=-r[j];co[k]+=coeff;
            }
            auto secant=[&](int x,int y){
                Big div=0,xpower=1,hom=1;
                for(int i=1;i<=7;i++){div+=co[i]*hom;xpower*=x;hom=y*hom+xpower;}
                return div;
            };
            auto enclose=[&](int i,int j){
                constexpr int div=32;
                Big low=div*secant(lo[i],lo[j]),high=div*secant(hi[i],hi[j]);
                Big inc=0,dec=0;
                for(int k=0;k<4;k++){
                    int x=(4*lo[i]+k*(lo[j]-lo[i]))/4;
                    int y=(4*hi[i]+(k+1)*(hi[j]-hi[i])+3)/4;
                    IntervalB S{1,1};for(int root:r)S=mulB(S,{x-root,y-root});
                    int weight=(7-2*k)*(hi[i]-lo[i])+(2*k+1)*(hi[j]-lo[j]);
                    if(S.first<0)dec+=S.first*420*weight;if(S.second>0)inc+=S.second*420*weight;
                }
                Big limit=2240;for(int k=0;k<6;k++)limit*=N;
                return IntervalB{std::max(-limit,std::max(low+dec,high-inc)),std::min(limit,std::min(low+inc,high-dec))};
            };
            if(other<0){if(enclose(a,b).first<enclose(c,d).second)return false;}
            else{
                // Virtual tangent at b, evaluated at a; c is the oppositely signed marker.
                auto G=enclose(std::min(b,c),std::max(b,c)),T=enclose(b,b),U=enclose(d,other);
                auto sub=[](IntervalB x,IntervalB y){return IntervalB{x.first-y.second,x.second-y.first};};
                auto v=mulB(diff(b,c),sub(G,U)),w=mulB(diff(a,b),sub(T,U));
                auto x=mulB(diff(b,c),sub(G,T)),y=mulB(diff(a,c),sub(T,U));
                if(sense==1 && std::min(v.second+w.second,x.second+y.second)>0)return false;
                if(sense==-1 && std::max(v.first+w.first,x.first+y.first)<0)return false;
            }
        }
        return true;
    }

    bool compare(int a,int b,int c,int d){
        for(int flip1=0;flip1<2;flip1++,std::swap(a,b)){
            for(int flip2=0;flip2<2;flip2++,std::swap(c,d)){
                Big bound=0;
                if(a!=c)bound+=mulB(diff(a,c),moment({a,b,c})).first;
                if(b!=d)bound+=mulB(diff(b,d),moment({b,c,d})).first;
                if(bound>=0)return true;
            }
        }
        return false;
    }
};
void replay(std::istream& f,const PatternB& p,Frame lo,Frame hi,int& n){
    int op;require(n>0&&bool(f>>op),"incomplete tree");n--;
    if(!tighten(lo,hi)){require(op==5,"unexpected clipped node");return;}require(op!=5,"false halfspace exclusion");
    if(op==0){
        int axis,m;require(bool(f>>axis>>m)&&0<=axis&&axis<3,"axis");axis++;
        require(lo[axis]<m&&m<hi[axis],"invalid partition");
        Frame left=hi,right=lo;
        for(int j=0;j<=axis;j++)left[j]=std::min(hi[j],m);
        for(int j=axis;j<5;j++)right[j]=std::max(lo[j],m);
        replay(f,p,lo,left,n);replay(f,p,right,hi,n);return;
    }
    LeafCheck l(p,lo,hi);
    if(op==1){require(l.empty,"nonempty geometry leaf");return;}
    require(op==2||op==3||op==4,"unknown op");int a,b,c,d;require(bool(f>>a>>b>>c>>d),"missing slopes");
    auto sign=[&](int i,int j){
        require(0<=i&&i<=j&&j<15,"bad indices");
        if(i==j)return ((p.qm>>i)&1)?1:-1;
        return ((p.pm>>j)&1)-((p.pm>>i)&1);
    };
    if(op==4){
        int last;require(bool(f>>last),"missing endpoint");
        require(0<=a&&a<15&&0<=b&&b<15&&0<=c&&c<15&&a!=c&&std::abs(a-b)==1,"virtual endpoints");
        int i=std::min(a,b),s=((p.qm>>i)&1)?1:-1;
        require(sign(i,i)==s&&sign(i+1,i+1)==-s,"critical bracket");
        require((((p.pm>>c)&1)?1:-1)==-s,"opposite marker");
        require(sign(d,last)==(s*(a-c)>0?-1:1),"bound on linear coefficient");
        require(l.empty||l.slopeTest(a,b,c,d,lo,hi,last,s),"tangent comparison");return;
    }
    require(sign(a,b)<0&&sign(c,d)>0,"slope binding");
    require(l.empty||(op==2?l.compare(a,b,c,d):l.slopeTest(a,b,c,d,lo,hi)),"uncertified secant comparison");
}
int main(int argc,char**argv){
    std::ifstream f(argv[1]);std::ofstream out(argv[2]);std::string t;int q,p,num;
    read_dist(argv[4]);readRows(argv[3]);while(f>>t>>q>>p>>num){activeRows=&restrictions.at({t,(unsigned)q,(unsigned)p});activeD=&bound_table.at({t,(unsigned)q,(unsigned)p});
        require(t.size()==15&&0<=q&&q<(1<<15)&&0<=p&&p<(1<<15)&&num>0,"header");
        PatternB pattern;pattern.qm=q;pattern.pm=p;std::array<int,5> used{};
        for(int j=0;j<15;j++){
            int d=t[j]-'0';require(d>=0&&d<=4&&used[d]<5-d,"tail");
            if(d==0)pattern.anchor[used[0]]=j;pattern.labels[j]=smallStart(d)+used[d]++;
        }
        replay(f,pattern,{0,0,0,0,N},{0,N,N,N,N},num);require(num==0,"extra tree nodes");
        out<<t<<" "<<q<<" "<<p<<"\n";
    }
    require(f.eof(),"unreadable certificate");
}
