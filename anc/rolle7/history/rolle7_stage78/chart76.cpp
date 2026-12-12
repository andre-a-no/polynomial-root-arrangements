#ifndef ROLLE_SCALE
#define ROLLE_SCALE 1024
#endif
#include "rank62.cpp"
#include <vector>
namespace scaled {
// The infinity marker exceeds every finite S*S/ratio bound for S <= 32768.
constexpr int S=ROLLE_SCALE, infinite=(1<<30)+65536;
int id(int i,int j,int k){return (i*28+j)*28+k;}
int up(int64_t n,int64_t d){return int((n+d-1)/d);}
struct Bound {int lo,hi;};
Bound coordinate(int i,int a,int b,const int*lo,const int*hi){
    if(i==a)return {0,0};if(i==b)return {S,S};
    if(a<i&&i<b){int q=id(a,i,b);return {lo[q],hi[q]};}
    if(i<a){
        int q=id(i,a,b),l=lo[q],h=hi[q];
        return {h==S?-infinite:-up(S*h,S-h),-S*l/(S-l)};
    }
    int q=id(a,b,i),l=lo[q],h=hi[q];
    return {S*S/h,l?up(S*S,l):infinite};
}
bool clipPair(Matrix&d,int i,int j,int l,int h){
    d[j][i]=std::min(d[j][i],-l);d[i][j]=std::min(d[i][j],h);
    return d[i][j]>0 && -d[j][i]<=d[i][j];
}
bool relate(Matrix&d,const int*lo,const int*hi){
    for(int i=0;i<26;++i)for(int j=i+1;j<27;++j)for(int k=j+1;k<28;++k){
        int q=id(i,j,k),l=lo[q],h=hi[q],xl=-d[j][i],xh=d[i][j],yl=-d[k][j],yh=d[j][k],zl=-d[k][i],zh=d[i][k];
        if(l<0||h>S||l>=S||h<=0||l>h)return false;
        int pl=std::max(l*zl/S,l*yl/(S-l)),ph=up(h*zh,S);
        if(h<S)ph=std::min(ph,up(h*yh,S-h));
        int rl=std::max((S-h)*zl/S,(S-h)*xl/h),rh=up((S-l)*zh,S);
        if(l>0)rh=std::min(rh,up((S-l)*xh,l));
        int tl=std::max(S*xl/h,S*yl/(S-l)),th=zh;
        if(l>0)th=std::min(th,up(S*xh,l));
        if(h<S)th=std::min(th,up(S*yh,S-h));
        if(!clipPair(d,i,j,pl,ph)||!clipPair(d,j,k,rl,rh)||!clipPair(d,i,k,tl,th))return false;
    }
    return true;
}
bool chart(int a,int b,const Layers& layers,int*lo,int*hi){
    Bound x[28];for(int t=0;t<28;++t)x[t]=coordinate(t,a,b,lo,hi);
    if(x[0].lo< -26000||x[27].hi>26000)return true;
    Matrix d{};
    for(int i=0;i<28;++i)for(int j=i+1;j<28;++j){
        // All internal coordinates lie between the two outer coordinates.
        int v=std::min(x[j].hi,x[27].hi)-std::max(x[i].lo,x[0].lo);
        int u=std::max(0,std::max(x[j].lo,x[0].lo)-std::min(x[i].hi,x[27].hi));
        if(!v||u>v)return false;
        d[i][j]=v;d[j][i]=-u;
    }
    for(int z=0;z<2;++z)
        if(!closure(d)||!relate(d,lo,hi)||!closure(d)||!rankSweep(d,layers))return false;
    if(!closure(d))return false;
    for(int i=0;i<26;++i)for(int j=i+1;j<27;++j)for(int k=j+1;k<28;++k){
        int q=id(i,j,k),xl=-d[j][i],xh=d[i][j],yl=-d[k][j],yh=d[j][k],zl=-d[k][i],zh=d[i][k];
        int l=std::max(S*xl/(xl+yh),S*xl/zh),h=std::min(up(S*xh,xh+yl),S-S*yl/zh);
        if(zl){l=std::max(l,S-up(S*yh,zl));h=std::min(h,up(S*xh,zl));}
        lo[q]=std::max(lo[q],l);hi[q]=std::min(hi[q],h);
        if(lo[q]>hi[q]||lo[q]>=S||hi[q]<=0)return false;
    }
    return true;
}
}
extern "C" int chart76(const char*w,int*lo,int*hi,int rounds){
    Layers layers(w);
    for(int z=0;z<rounds;++z){
        for(int n=7;n>=2;--n){
            if(!scaled::chart(layers.pos[n][0],layers.pos[n][n-1],layers,lo,hi))return 0;
        }
    }
    return 1;
}
