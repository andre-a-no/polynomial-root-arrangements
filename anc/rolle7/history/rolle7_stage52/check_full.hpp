#pragma once
#include <tuple>
namespace audit28{
using I=__int128_t;
using IV=std::pair<int,int>;
using R=std::pair<I,I>;
using Tag=std::tuple<std::string,unsigned,unsigned>;
struct Word{std::string value;std::vector<std::array<int,7>> data;};
std::map<Tag,Word> codes;Word* active;
void read(const char* path){
    std::ifstream in(path);std::string t,w;unsigned q,p;int n;
    while(in>>t>>q>>p>>w>>n){require(n>=0&&w.size()==28,"invalid augmented word");Word rec{w,{}};
        for(int k=0;k<n;k++){std::array<int,7> row{};for(int &x:row)require(bool(in>>x),"missing bracket row");rec.data.push_back(row);}
        codes.emplace(Tag{t,q,p},rec);}
}
int floorq(long long z,long long n){return (z-((z%n+n)%n))/n;}
struct Matrix{
    std::array<std::array<IV,28>,6> box;
    std::array<int,28> p,q;
    std::array<Frame,8> roots;
    bool empty=false;
    Matrix(const LeafCheck& leaf,Frame lower,Frame upper){
        const auto& w=active->value;int c0=0,c1=0;
        for(int i=27;i>=0;i--){p[i]=w[i]=='0'?0:1-2*(c0%2);q[i]=w[i]=='1'?0:1-2*(c1%2);c0+=w[i]=='0';c1+=w[i]=='1';}
        for(int v=0;v<8;v++){roots[v]=lower;for(int k=1;k<4;k++)if((v>>(k-1))&1)roots[v][k]=upper[k];}
        for(int z=0;z<6;z++){
            int min0=z?lower[z-1]:0,max0=z?upper[z-1]:0;
            auto& row=box[z];int f=0;IV left{-N/2-max0,-N/2-min0},right{N+N/2-max0,N+N/2-min0};
            for(int i=0;i<28;i++){
                row[i]={left.first,right.second};if(w[i]<'2')continue;
                row[i]=z?leaf.rel[z-1][f]:IV{leaf.lo[f],leaf.hi[f]};f++;
            }
            require(f==15,"fixed points");
            for(auto& d:active->data){
                auto [i,a,b,k,m,e,h]=d;
                require(0<=i&&i<28&&w[i]<'2'&&-1<=a&&a<i&&i<b&&b<=28&&(a<0||w[a]>='2')&&(b==28||w[b]>='2'),"bracket indices");
                require(k>=0&&k<=N&&m>=0&&m<=N&&h>=0&&e>=0,"bracket weights");
                auto l=a<0?left:row[a],r=b==28?right:row[b];
                row[i].first=std::max(row[i].first,l.first+floorq((long long)k*(r.first-l.first),N)-e);
                row[i].second=std::min(row[i].second,l.second-floorq(-(long long)m*(r.second-l.second),N)+h);
            }
            for(int i=0;i<27;i++)row[i+1].first=std::max(row[i+1].first,row[i].first);
            for(int i=27;i>0;i--)row[i-1].second=std::min(row[i-1].second,row[i].second);
            for(int i=0;i<28;i++)if(row[i].first>row[i].second||(i&&row[i-1].first>=row[i].second))empty=true;
        }
    }
    int sign(int i,int j)const{
        require(i>=0&&j>=i&&j<28,"bad new form");
        if(i==j)return q[i];if(p[i]==p[j]){require(!p[i],"uninformative height pair");return 0;}
        return p[j]>p[i]?1:-1;
    }
    R delta(int a,int b){
        if(a==b)return {0,0};int l=a<b?-2*N:0,h=a<b?0:2*N;
        for(auto& row:box){l=std::max(l,row[a].first-row[b].second);h=std::min(h,row[a].second-row[b].first);}return {l,h};
    }
    R integral(std::array<int,3> nodes){
        std::sort(nodes.begin(),nodes.end());std::map<std::array<int,3>,R> acc;acc[{0,0,0}]={1,1};
        for(int k=1;k<=5;k++){
            decltype(acc) next;
            for(const auto& [key,v]:acc)for(int t=0;t<3;t++){
                auto powers=key;powers[t]++;auto interval=box[k][nodes[t]];
                auto term=mulB(v,{interval.first,interval.second});next[powers].first+=term.first;next[powers].second+=term.second;
            }
            acc.swap(next);
        }
        R s{};for(const auto& [powers,v]:acc){int fac=1;for(int z:powers)for(int i=2;i<=z;i++)fac*=i;s.first+=fac*v.first;s.second+=fac*v.second;}return s;
    }
    bool check(int op,int a,int b,int c,int d){
        int l=sign(a,b),u=sign(c,d);require(l<=0&&u>=0&&(a!=c||b!=d),"bad slope inequality");bool strict=l||u;
        if(op==9){
            for(int i=0;i<2;i++,std::swap(a,b))for(int j=0;j<2;j++,std::swap(c,d)){
                I bound=0;if(a!=c)bound+=mulB(delta(a,c),integral({a,b,c})).first;
                if(b!=d)bound+=mulB(delta(b,d),integral({b,c,d})).first;
                if(bound>0||(strict&&bound==0))return true;
            }return false;
        }
        for(const auto& root:roots){
            std::array<I,7> coefficients{};
            for(int subset=0;subset<32;subset++){
                int exponent=6-__builtin_popcount((unsigned)subset);I h=420/exponent;
                for(int j=0;j<5;j++)if((subset>>j)&1)h*=-root[j];coefficients[exponent]+=h;
            }
            auto at=[&](int x){I s=0,p=1;for(int i=1;i<=6;i++){p*=x;s+=p*coefficients[i];}return s;};
            auto avg=[&](int i,int j,int side){I sum=0;int weights[7]={41,216,27,272,27,216,41};
                for(int k=0;k<=6;k++){
                    auto x=box[0][i],y=box[0][j];
                    int L=x.first+floorq(k*(y.first-x.first),6),H=x.second-floorq(-k*(y.second-x.second),6);
                    I m=at(L);auto add=[&](int z){if(L<=z&&z<=H)m=side>0?std::max(m,at(z)):std::min(m,at(z));};
                    add(H);for(int z:root)add(z);sum+=weights[k]*m;
                }return sum;};
            I lower=avg(a,b,-1),upper=avg(c,d,1);
            if(lower<upper||(!strict&&lower==upper))return false;
        }return true;
    }
};
}
