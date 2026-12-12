#include "reciprocal63.cpp"
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <tuple>
using std::vector;
constexpr int INF=1000000000, NN=M*M*M;
#ifdef EXTEND_GEOMETRY
extern "C" void bridgeInit(const char*,int*,int*);
extern "C" void bridgeRows(const long long*,int);
extern "C" int bridgeStep(const char*,int*,int*,int*,int*,int);
#endif
struct Bounds{std::array<int,33> left{},right{};std::array<int,NN> lo{},hi{};Bounds(){hi.fill(S);} Box view(){return {lo.data(),hi.data()};}};
struct Term{int i;long long c;};using Row=vector<Term>;
static vector<Row> rows;
static int floorD(long long x,long long d){assert(d>0);long long v=x/d-(x%d<0);return std::max(-1000000000LL,std::min(1000000000LL,v));}
static int ceilD(long long x,long long d){return -floorD(-x,d);}
static bool chart(Box box,int a,int b){
    int lo[M],hi[M];
    for(int i=0;i<M;++i){
        if(i==a||i==b){lo[i]=hi[i]=i==a?0:S;continue;}
        if(i<a){
            auto u=box.get({key(i,a,b),false});
            if(u.l>=S)return false;
            lo[i]=u.h==S?-INF:floorD(-S*u.h,S-u.h);hi[i]=ceilD(-S*u.l,S-u.l);
        }else if(i>b){
            auto u=box.get({key(a,b,i),false});if(u.h<=0)return false;
            lo[i]=S*S/u.h;hi[i]=u.l?ceilDiv(S*S,u.l):INF;
        }else{auto u=box.get({key(a,i,b),false});lo[i]=u.l;hi[i]=u.h;}
    }
    for(const auto& row:rows){
        long long val=0;int unknown=0;
        for(auto [i,c]:row){int e=c>0?hi[i]:lo[i];if(std::abs(e)==INF)++unknown;else val+=c*e;}
        if(unknown>1)continue;
        if(!unknown&&val<0)return false;
        for(auto [i,c]:row){
            int end=c>0?hi[i]:lo[i];bool inf=std::abs(end)==INF;
            if(unknown-int(inf)>0)continue;
            long long other=val-(inf?0:c*end);
            if(c>0){int bound=floorD(-other,c);if(bound<INF)lo[i]=std::max(lo[i],bound);}
            else{int bound=ceilD(other,-c);if(bound>-INF)hi[i]=std::min(hi[i],bound);}
            if(lo[i]>hi[i])return false;
        }
    }
    for(int i=1;i<M;++i)lo[i]=std::max(lo[i],lo[i-1]);
    for(int i=M-1;i>0;--i)hi[i-1]=std::min(hi[i-1],hi[i]);
    for(int i=0;i<M;++i){
        if(lo[i]>hi[i])return false;
        if(i<a){
            int l=std::max(0,-hi[i]),h=-lo[i];if(h<=0)return false;
            if(!box.clip({key(i,a,b),false},floorD(1LL*S*l,S+l),h==INF?S:ceilD(1LL*S*h,S+h)))return false;
        }else if(i>b){
            int l=std::max(S,lo[i]),h=hi[i];if(h<=S)return false;
            if(!box.clip({key(a,b,i),false},h==INF?0:S*S/h,ceilD(S*S,l)))return false;
        }else if(i!=a&&i!=b&&!box.clip({key(a,i,b),false},lo[i],hi[i]))return false;
    }
    return true;
}
static std::string word;static vector<std::pair<int,int>> selected,others;
static vector<std::pair<int,int>> priorities,tree;static int used,limit;
static bool augmented=false;
static bool contract(Bounds& z){
    for(int r=0;r<4;++r){
        if(!reciprocal(word.c_str(),z.lo.data(),z.hi.data(),2,1))return false;
        for(auto [a,b]:selected)if(!chart(z.view(),a,b))return false;
        if(r==0)for(auto [a,b]:others)if(!chart(z.view(),a,b))return false;
#ifdef EXTEND_GEOMETRY
        if(!bridgeStep(word.c_str(),z.lo.data(),z.hi.data(),z.left.data(),z.right.data(),2))return false;
#endif
    }
    return true;
}
static bool visit(Bounds& z,bool check){
    if(!check&&++used>limit)return false;
    bool possible=contract(z);
    if(!possible){if(check){if(used>=(int)tree.size()||tree[used++]!=std::make_pair(-1,0))return false;}else tree.push_back({-1,0});return true;}
    int k=-1,t=0;
    if(check){if(used>=(int)tree.size())return false;std::tie(k,t)=tree[used++];if(k<0||k>=NN+33)return false; if(k>=NN){int j=k-NN;if(!augmented||!(z.left[j]<t&&t<z.right[j]))return false;}else if(!(z.lo[k]<t&&t<z.hi[k]))return false;}
    else{
        int best=0;for(auto [j,w]:priorities){int score=(z.hi[j]-z.lo[j])*w;if(score>best&&z.hi[j]-z.lo[j]>1){best=score;k=j;}}
        if(augmented){
            // Abscissae use 512 units, coefficients use 2^22 units.
            for(int j=0;j<33;++j){int width=z.right[j]-z.left[j];if(width<=1)continue;
                int weight=j<28?(word[j]>='2'?6:2):(j==28?12:j==29?9:4);
                int score=j<28?weight*width:static_cast<long long>(weight)*width/8192;
                if(score>best){best=score;k=NN+j;}
            }
        }
        if(k<0)return false;t=k<NN?(z.hi[k]+z.lo[k])/2:z.left[k-NN]+(z.right[k-NN]-z.left[k-NN])/2;
        tree.push_back({k,t});
    }
    auto left=new Bounds(z);if(k<NN)left->hi[k]=t;else left->right[k-NN]=t;bool ok=visit(*left,check);delete left;if(!ok)return false;
    if(k<NN)z.lo[k]=t;else z.left[k-NN]=t;return visit(z,check);
}
int main(int argc,char**argv){
    std::ifstream in(argv[1]);in>>word;assert(word.size()==28);Bounds z;int nr;
    in>>nr;while(nr--){int n;in>>n;Row row;while(n--){int i;long long c;in>>i>>c;assert(0<=i&&i<28&&std::abs(c)<=(1<<24));row.push_back({i,c});}rows.push_back(row);}
    int cuts;in>>cuts;while(cuts--){int a,b,c,l,h;in>>a>>b>>c>>l>>h;int k=key(a,b,c);z.lo[k]=l;z.hi[k]=h;}
    assert(in);
#ifdef EXTEND_GEOMETRY
    bridgeInit(word.c_str(),z.left.data(),z.right.data());
    int extra=0;
    if(in>>extra){
        assert(extra==33);augmented=true;
        for(int i=0;i<33;++i){int l,h;in>>l>>h;z.left[i]=std::max(l,z.left[i]);z.right[i]=std::min(h,z.right[i]);}
        int nr;in>>nr;std::vector<long long> terms(nr*34);for(auto&t:terms)in>>t;
        assert(in);bridgeRows(terms.data(),nr);
    }
#endif
    for(int a=0;a<M;++a)for(int b=a+1;b<M;++b){
        if((a==0&&b==27)||(word[a]==word[b]&&word[a]>='2'))selected.push_back({a,b});
        else if(word[a]==word[b]||word[a]=='5'||word[b]=='5')others.push_back({a,b});
        for(int i=a+1;i<b;++i){int w=1+(a==0&&b==27?2:0)+(word[a]==word[b]?2:0)+(word[a]==word[b]&&word[i]==word[a]+1?3:0);priorities.push_back({key(a,i,b),w});}
    }
    std::string mode=argv[2];
    if(mode=="bounds"){if(!contract(z))return 3;for(int a=0;a<M;++a)for(int b=a+1;b<M;++b)for(int c=b+1;c<M;++c)std::cout<<z.lo[key(a,b,c)]<<' '<<z.hi[key(a,b,c)]<<'\n';return 0;}
    bool check=mode=="check";
    if(check){std::ifstream f(argv[3]);int k,t;while(f>>k>>t)tree.push_back({k,t});}
    else limit=std::stoi(mode);
    if(visit(z,check)){if(check){if(used!=(int)tree.size())return 2;std::cout<<used<<'\n';}else{std::ofstream f(argv[3]);for(auto [k,t]:tree)f<<k<<' '<<t<<'\n';}}
    else if(check)return 2;
}
