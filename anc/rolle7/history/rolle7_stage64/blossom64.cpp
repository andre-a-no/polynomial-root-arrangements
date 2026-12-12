// Bernstein coefficients of every derivative on intervals between marked roots.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <tuple>
#include <cstdint>
#include <cstdlib>
using I=long long;using W=__int128_t;
constexpr int N=28,Q=4096;constexpr I U=1LL<<48;
using Bounds=std::array<std::array<int,N>,N>;
extern "C" int rank62(const char*,int*,int);
struct R{I l=-U,h=U;bool meet(I a,I b){l=std::max(l,a);h=std::min(h,b);return l<=h;}};
struct Table{R at[8][8];};
static std::string word;static int roots[8][7],cnt[8],leftcnt[N][8],sgn[N][8];
static std::vector<std::pair<int,int>> pairs;static int budget,used;struct Step{int a,b,t;};static std::vector<Step> tree;
static I floorW(W a,I b){return static_cast<I>(a/b-(a%b<0));}
static I ceilW(W a,I b){return -floorW(-a,b);}
static R times(R a,I l,I h,I den){
    W ps[4]={W(a.l)*l,W(a.l)*h,W(a.h)*l,W(a.h)*h};
    return {floorW(*std::min_element(ps,ps+4),den),ceilW(*std::max_element(ps,ps+4),den)};
}
static bool close(Bounds& d){
    for(int k=0;k<N;k++)for(int i=0;i<N;i++){
        if(d[i][k]+d[k][i]<0)return false;
        for(int j=0;j<N;j++)d[i][j]=std::min(d[i][j],d[i][k]+d[k][j]);
    }
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(d[i][j]<=0||d[i][j]+d[j][i]<0)return false;
    return true;
}
static bool clipRoot(int n,int j,int a,int b,R& v){
    if(j==0||j==n){
        int x=j==0?a:b;
        if(!sgn[x][n])return v.meet(0,0);
        return sgn[x][n]>0?v.meet(0,U):v.meet(-U,0);
    }
    return true;
}
static bool product_bounds(const Bounds& d,int a,int b,int n,Table& z){
    R c[8],out[8];c[0]={U,U};
    for(int k=1;k<=n;k++){
        int r=roots[n][k-1];
        for(int j=0;j<=k;j++){
            R sa{0,0},sb{0,0};
            if(j<k)sa=times(c[j],-d[a][r],d[r][a],Q);
            if(j>0)sb=times(c[j-1],-d[b][r],d[r][b],Q);
            out[j]={floorW((k-j)*sa.l+j*sb.l,k),ceilW((k-j)*sa.h+j*sb.h,k)};
        }
        std::copy(out,out+k+1,c);
    }
    for(int j=0;j<=n;j++)
        if(!z.at[n][j].meet(c[j].l,c[j].h)||!clipRoot(n,j,a,b,z.at[n][j]))return false;
    return true;
}
static bool variations(Table& z,int n,int a,int b){
    // Bit k of a state records whether exactly k sign changes are possible.
    int want=leftcnt[b][n]-leftcnt[a][n]-(sgn[a][n]==0);
    unsigned last[3]={0,1,0};
    for(int j=0;j<=n;j++){
        R v=z.at[n][j];bool e=j==0||j==n;int exact=e?sgn[j?b:a][n]:9;
        bool neg=v.l<0&&(exact==9||exact<0),pos=v.h>0&&(exact==9||exact>0);
        bool zero=v.l<=0&&v.h>=0&&(exact==9||exact==0);
        unsigned nxt[3]={};
        if(zero)std::copy(last,last+3,nxt);
        if(neg)nxt[0]|=last[0]|last[1]|(last[2]<<1);
        if(pos)nxt[2]|=last[2]|last[1]|(last[0]<<1);
        std::copy(nxt,nxt+3,last);
    }
    return ((last[0]|last[1]|last[2])&(1u<<want))!=0;
}
static bool project(Bounds& d,int a,int b,Table& z,std::array<std::array<R,8>,N>& v){
    I lo=-d[b][a],hi=d[a][b];
    z.at[0][0]={U,U};
    for(int n=1;n<8;n++){
        if(!z.at[n][0].meet(v[a][n].l,v[a][n].h)||!z.at[n][n].meet(v[b][n].l,v[b][n].h))return false;
        if(!product_bounds(d,a,b,n,z))return false;
    }
    for(int pass=0;pass<3;pass++)for(int nn=1;nn<=7;nn++){
        int n=(pass==1)?8-nn:nn;
        for(int jj=0;jj<n;jj++){
            int j=pass==1?n-1-jj:jj;
            R& x=z.at[n][j];R& y=z.at[n][j+1];R& slope=z.at[n-1][j];
            R delta=times(slope,lo,hi,Q);
            if(!y.meet(x.l+delta.l,x.h+delta.h)||!x.meet(y.l-delta.h,y.h-delta.l))return false;
            I low=y.l-x.h,high=y.h-x.l;
            if(hi<=0)return false;
            I rl=low>=0?floorW(W(low)*Q,hi):lo?floorW(W(low)*Q,lo):-U;
            I rh=high<=0?ceilW(W(high)*Q,hi):lo?ceilW(W(high)*Q,lo):U;
            if(!slope.meet(rl,rh))return false;
            if(slope.h>0&&low>0)lo=std::max(lo,floorW(W(low)*Q,slope.h));
            if(slope.l<0&&high<0)lo=std::max(lo,floorW(W(-high)*Q,-slope.l));
            if(slope.l>0)hi=std::min(hi,ceilW(W(high)*Q,slope.l));
            if(slope.h<0)hi=std::min(hi,ceilW(W(-low)*Q,-slope.h));
            if(hi<=0||hi<lo)return false;
        }
        if(!variations(z,n,a,b))return false;
    }
    d[b][a]=-lo;d[a][b]=hi;
    for(int n=1;n<=7;n++)if(!v[a][n].meet(z.at[n][0].l,z.at[n][0].h)||!v[b][n].meet(z.at[n][n].l,z.at[n][n].h))return false;
    return true;
}
static bool contract(Bounds& d){
    std::array<std::array<R,8>,N> values{};
    for(int sweep=0;sweep<3;sweep++){
        if(!rank62(word.c_str(),d[0].data(),2))return false;
        for(auto pair:pairs){
            auto [a,b]=pair;Table table;
            if(!project(d,a,b,table,values))return false;
        }
    }
    return close(d);
}
static bool visit(Bounds d,bool audit){
    if(!audit&&++used>budget)return false;
    bool ok=contract(d);Step t{};
    if(audit){if(used>=(int)tree.size())return false;t=tree[used++];}
    if(!ok){if(audit)return t.a==-1&&t.b==0&&t.t==0;tree.push_back({-1,0,0});return true;}
    if(!audit){
        int best=0;
        for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
            int width=d[i][j]+d[j][i],w=1;
            if(i==0||j==N-1)w+=3;
            if(word[i]==word[j])w+=2;if(j-i<6)w+=1;
            if(width>1&&width*w>best){best=width*w;t={i,j,(d[i][j]-d[j][i])/2};}
        }
        if(!best)return false;tree.push_back(t);
    }
    auto [a,b,v]=t;
    if(a<0||b<=a||b>=N||v<=-d[b][a]||v>=d[a][b])return false;
    Bounds left=d;left[a][b]=v;d[b][a]=-v;
    return visit(left,audit)&&visit(d,audit);
}
int main(int argc,char**argv){
    std::ifstream in(argv[1]);in>>word;assert(word.size()==28);
    for(int i=0;i<N;i++){int n=7-(word[i]-'0');assert(n>=1&&n<=7&&cnt[n]<n);roots[n][cnt[n]++]=i;}
    for(int n=1;n<=7;n++)for(int i=0;i<N;i++){
        int c=0;for(int j=0;j<n;j++)c+=roots[n][j]<i;leftcnt[i][n]=c;
        sgn[i][n]=word[i]=='0'+7-n?0:(n-c)%2?-1:1;
    }
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)pairs.emplace_back(i,j);
    Bounds d;for(auto&r:d)for(auto&v:r){in>>v;assert(std::abs(v)<=Q);}assert(in);
    bool audit=std::string(argv[2])=="check";
    if(std::string(argv[2])=="bounds"){
        bool ok=contract(d);if(!ok)return 3;for(auto&r:d)for(auto v:r)std::cout<<v<<' ';return 0;
    }
    if(audit){std::ifstream f(argv[3]);Step s;while(f>>s.a>>s.b>>s.t)tree.push_back(s);}
    else budget=std::stoi(argv[2]);
    bool ok=visit(d,audit);
    if(audit){if(!ok||used!=(int)tree.size())return 2;std::cout<<used;}
    else if(ok){std::ofstream f(argv[3]);for(auto v:tree)f<<v.a<<' '<<v.b<<' '<<v.t<<'\n';}
}
