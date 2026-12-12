#include <bits/stdc++.h>
namespace inherited {
#define main previous_main
#include "box61.cpp"
#undef main
}
extern "C" int rank62(const char*,int*,int);
namespace bridge{
constexpr int S=1024,M=28,U=4096,scale=U/inherited::XQ;
int key(int a,int b,int c){return (a*M+b)*M+c;}
int ceilD(int a,int b){return a/b+(a%b>0);}
int floorD(int a,int b){return a/b-(a%b<0);}
struct Span{int a,b;};
static bool clamp(Span&z,int lo,int hi){z.a=std::max(z.a,lo);z.b=std::min(z.b,hi);return z.a<=z.b&&z.b>0;}
static bool mul(Span& part,Span& whole,Span theta){
    if(!clamp(part,theta.a*whole.a/S,ceilD(theta.b*whole.b,S)))return false;
    return theta.b&&clamp(whole,S*part.a/theta.b,theta.a?ceilD(S*part.b,theta.a):12*U);
}
}
extern "C" void bridgeInit(const char* w,int* low,int* high){
    using namespace inherited;word=w;fixedRows.clear();
    for(int n=0;n<8;n++){binom[n][0]=binom[n][n]=1;for(int k=1;k<n;k++)binom[n][k]=binom[n-1][k-1]+binom[n-1][k];layer[n].clear();}
    for(int i=0;i<28;++i){deg[i]=7-(w[i]-'0');layer[deg[i]].push_back(i);low[i]=-(deg[i]-1)*XQ;high[i]=(deg[i]-1)*XQ;}
    for(int p=0;p<=28;p++)for(int n=1;n<=7;n++)signAt[p][n]=count_if(layer[n].begin(),layer[n].end(),[&](int i){return i>=p;})%2?-1:1;
    low[layer[2][0]]=high[layer[2][0]]=-XQ;low[layer[2][1]]=high[layer[2][1]]=XQ;
    for(int i=28;i<33;++i){low[i]=-CQ;high[i]=CQ;}
}
extern "C" int bridgeStep(const char* w,int* ratioLo,int* ratioHi,int* low,int* high,int rounds){
    using namespace bridge;inherited::Box box;
    std::copy(low,low+33,box.l.begin());std::copy(high,high+33,box.h.begin());
    Span d[M][M]{};int m=inherited::layer[1][0];int bounds[M][M]{};
    for(int i=0;i<M;++i)for(int j=i+1;j<M;++j)
        d[i][j]={std::max(0,(low[j]-high[i])*scale),(high[j]-low[i])*scale};
    for(int r=0;r<rounds;++r){
        for(int i=0;i<M;++i)for(int j=i+1;j<M;++j)for(int k=j+1;k<M;++k){
            int id=key(i,j,k);Span theta{ratioLo[id],ratioHi[id]};
            auto&x=d[i][j];auto&y=d[j][k];auto&z=d[i][k];
            if(!mul(x,z,theta)||!mul(y,z,{S-theta.b,S-theta.a}))return 0;
            if(!clamp(z,x.a+y.a,x.b+y.b)||!clamp(x,z.a-y.b,z.b-y.a)||!clamp(y,z.a-x.b,z.b-x.a))return 0;
        }
        for(int i=0;i<M;++i)for(int j=i+1;j<M;++j){bounds[i][j]=d[i][j].b;bounds[j][i]=-d[i][j].a;}
        if(!rank62(w,&bounds[0][0],2))return 0;
        for(int i=0;i<M;++i){
            box.l[i]=std::max(box.l[i],floorD(-bounds[i][m],scale));box.h[i]=std::min(box.h[i],ceilD(bounds[m][i],scale));
            for(int j=i+1;j<M;++j)d[i][j]={-bounds[j][i],bounds[i][j]};
        }
        if(!inherited::order(box)||!inherited::linear(box)||!inherited::sites(box))return 0;
        std::vector<int> probes={0,-inherited::XQ,inherited::XQ};
        for(int i=0;i<M;++i){probes.push_back((box.l[i]+box.h[i])/2);if(!(i%3)){probes.push_back(box.l[i]);probes.push_back(box.h[i]);}}
        std::sort(probes.begin(),probes.end());probes.erase(std::unique(probes.begin(),probes.end()),probes.end());
        for(int t:probes)if(!inherited::sample(box,t))return 0;
        if(!inherited::order(box))return 0;
        for(int i=0;i<M;++i)for(int j=i+1;j<M;++j){
            if(!clamp(d[i][j],(box.l[j]-box.h[i])*scale,(box.h[j]-box.l[i])*scale))return 0;
        }
        for(int i=0;i<M;++i)for(int j=i+1;j<M;++j)for(int k=j+1;k<M;++k){
            int id=key(i,j,k);auto x=d[i][j],y=d[j][k],z=d[i][k];
            ratioLo[id]=std::max({ratioLo[id],S*x.a/(x.a+y.b),S*x.a/z.b});
            ratioHi[id]=std::min({ratioHi[id],ceilD(S*x.b,x.b+y.a),z.a?ceilD(S*x.b,z.a):S});
            if(ratioLo[id]>ratioHi[id]||ratioLo[id]>=S||ratioHi[id]<=0)return 0;
        }
    }
    std::copy(box.l.begin(),box.l.end(),low);std::copy(box.h.begin(),box.h.end(),high);return 1;
}

extern "C" void bridgeRows(const long long* terms,int n){
    using namespace inherited;fixedRows.clear();
    for(int k=0;k<n;++k){const long long* s=terms+k*34;Row r;r.constant=Wide(s[33])*CQ;
        for(int j=0;j<33;++j)if(s[j]){assert(std::abs(s[j])<(1LL<<39));r.terms.push_back({j,s[j]*(j<28?CQ/XQ:1LL)});}
        fixedRows.push_back(std::move(r));}
}
