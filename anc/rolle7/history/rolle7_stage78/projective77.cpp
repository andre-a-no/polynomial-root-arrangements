#ifndef ROLLE_SCALE
#define ROLLE_SCALE 1024
#endif
#include <algorithm>
#include <array>
#include <cassert>
namespace jet_rank {
constexpr int N=28,S=ROLLE_SCALE;
using Wide=__int128_t;
struct Param {int key=-1,side=0;};
struct Test {
    int n=0,at=0;
    Param p[7];
    int need[2][8]{};
};
int idx(int a,int b,int c){return (a*N+b)*N+c;}
bool passes(const Test& e,const int*v,bool upper){
    int t=v[e.n];
    if(t==0||t==S)return true;
    std::array<Wide,8> f{};f[0]=1;
    int m=0;
    for(int j=0;j<e.n;++j){
        int side=e.p[j].side;
        int a=side<0?t:side>0?t-S:0,b=v[j];
        if(!b){assert(a);continue;} // Its root is at infinity in the limiting corner.
        for(int k=m+1;k>0;--k)f[k]=a*f[k]+b*f[k-1];
        f[0]*=a;++m;
    }
    int variation=0,last=1,zeros=0;
    for(int d=m-1;d>=1;--d){
        if(!f[d])++zeros;
        else{int s=f[d]>0?1:-1;variation+=s!=last;last=s;zeros=0;}
        int allowed=e.n-m+(upper?variation+zeros:m-d-variation);
        if(allowed<e.need[upper][d])return false;
    }
    return true;
}
bool apply(const Test& e,int *lo,int *hi){
    int l[8],h[8];bool reversed[8]{};int keys[8];
    for(int j=0;j<=e.n;++j){
        int key=j==e.n?e.at:e.p[j].key;keys[j]=key;
        // For each left exterior root store L=1-ratio(x,left,y).
        reversed[j]=j<e.n&&key>=0&&e.p[j].side<0;
        l[j]=key<0?S:reversed[j]?S-hi[key]:lo[key];
        h[j]=key<0?S:reversed[j]?S-lo[key]:hi[key];
        if(l[j]>h[j])return false;
    }
    for(bool up:{false,true}){
        int v[8];bool high[8];
        for(int j=0;j<=e.n;++j){
            // Increasing t moves all roots left. Increasing L moves a left root right.
            high[j]=up==(j<e.n&&e.p[j].side<0);
            v[j]=high[j]?h[j]:l[j];
        }
        if(!passes(e,v,up))return false;
        for(int j=0;j<=e.n;++j){
            int best=v[j],bad=high[j]?l[j]:h[j];if(best==bad)continue;
            v[j]=bad;
            if(!passes(e,v,up)){
                for(int s=0;s<5&&std::abs(best-bad)>1;++s){
                    int mid=(best+bad)/2;v[j]=mid;
                    if(passes(e,v,up))best=mid;else bad=mid;
                }
                // Rounded outwards: preserve the entire continuous transition interval.
                if(high[j])l[j]=bad;else h[j]=bad;
            }
            v[j]=high[j]?h[j]:l[j];
        }
    }
    for(int j=0;j<=e.n;++j)if(keys[j]>=0){
        int k=keys[j];lo[k]=std::max(lo[k],reversed[j]?S-h[j]:l[j]);
        hi[k]=std::min(hi[k],reversed[j]?S-l[j]:h[j]);
        if(lo[k]>hi[k]||lo[k]>=S||hi[k]<=0)return false;
    }
    return true;
}
}
extern "C" int projective77(const char*w,int*lo,int*hi,int rounds){
    using namespace jet_rank;
    int roots[8][7]{},sizes[8]{};
    for(int i=0;i<N;++i){int n=7-(w[i]-'0');roots[n][sizes[n]++]=i;}
    for(int turn=0;turn<rounds;++turn)for(int n=3;n<=7;++n)for(int y=1;y<N-1;++y){
        int a=-1,b=N;
        for(int j=0;j<n;++j){int x=roots[n][j];if(x<y)a=x;else if(x>y)b=std::min(b,x);}
        if(a<0||b==N)continue;
        Test e;e.n=n;e.at=idx(a,y,b);
        for(int j=0;j<n;++j){int x=roots[n][j];
            e.p[j]={x<a?idx(x,a,y):x>b?idx(y,b,x):-1,(x>y)-(x<y)};
        }
        for(int d=1;d<n;++d)for(int k=0;k<n-d;++k){
            int x=roots[n-d][k];e.need[0][d]+=x<=y;e.need[1][d]+=x>=y;
        }
        if(!apply(e,lo,hi))return 0;
    }
    return 1;
}
