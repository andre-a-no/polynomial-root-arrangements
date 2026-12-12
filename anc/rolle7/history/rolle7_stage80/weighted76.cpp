#ifndef ROLLE_SCALE
#define ROLLE_SCALE 1024
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>
namespace weighted {
using Wide=__int128_t;
constexpr int S=ROLLE_SCALE;
struct Factor {int key,kind;};
struct Window {std::array<Factor,7> factors;int n,dir,p,q;};
int key(int a,int b,int c){return (a*28+b)*28+c;}
int digit_sign(const char*w,int i,int d){
    if(w[i]=='0'+d)return 0;int t=1;
    for(int j=i+1;j<28;++j)if(w[j]=='0'+d)t=-t;
    return t;
}
int direction(const char*w,int a,int b,int d,int p,int q){
    int mn=1,mx=-1;
    auto add=[&](int s){if(s){mn=std::min(mn,s);mx=std::max(mx,s);}};
    for(int j=0;j<=p+q;++j){
        if(j>=q)add(((j+q)%2?-1:1)*digit_sign(w,b,d-1-j));
        if(j>=p)add((p%2?1:-1)*digit_sign(w,a,d-1-j));
    }
    return mn>mx?0:mn==mx?mn:2;
}
int fact(int n){int v=1;for(int j=2;j<=n;++j)v*=j;return v;}
bool clip(const Window&w,int*lo,int*hi){
    int l[7],h[7],M=1<<w.n;
    for(int j=0;j<w.n;++j){
        const auto f=w.factors[j];
        l[j]=f.key>=0?lo[f.key]:(f.kind==1?0:S);
        h[j]=f.key>=0?hi[f.key]:l[j];
    }
    Wide v[128];
    for(int mask=0;mask<M;++mask){
        int p=w.p,q=w.q,sg=w.dir;
        for(int j=0;j<w.n;++j){
            int k=w.factors[j].kind;bool one=(mask>>j)&1;
            if(k==0){if(one){++q;sg=-sg;}else ++p;}
            else if(k==1){if(!one)++p;}else if(one)++q;
        }
        // p+q never exceeds 10 in either caller. Common normalization is positive.
        v[mask]=Wide(sg)*fact(p)*fact(q)*(39916800/fact(p+q+1));
    }
    for(int i=0;i<w.n;++i){int step=1<<i;
        for(int g=0;g<M;g+=2*step)for(int j=g;j<g+step;++j){
            Wide a=v[j],d=v[j+step]-a;
            v[j]=a*S+d*l[i];v[j+step]=a*S+d*h[i];
        }
    }
    if(*std::max_element(v,v+M)<0)return false;
    if(*std::min_element(v,v+M)>=0)return true;
    for(int i=0;i<w.n;++i)if(l[i]<h[i]){
        int step=1<<i;Wide a=v[0],b=v[step];
        for(int j=0;j<M;++j){Wide& val=(j&step)?b:a;val=std::max(val,v[j]);}
        int id=w.factors[i].key,width=h[i]-l[i];
        if(a<0)lo[id]=std::max(lo[id],l[i]+int((-a*width)/(b-a)));
        if(b<0)hi[id]=std::min(hi[id],h[i]-int((-b*width)/(a-b)));
        if(lo[id]>hi[id])return false;
    }
    return true;
}
Window window(const char*w,int a,int b,int d,int p,int q,int& ext,int& inside){
    Window res{};res.p=p;res.q=q;ext=1;inside=0;
    for(int j=0;j<28;++j)if(w[j]=='0'+d){
        if(j<=a)res.factors[res.n++]={j==a?-1:key(j,a,b),1};
        else if(j>=b){res.factors[res.n++]={j==b?-1:key(a,b,j),2};ext=-ext;}
        else{res.factors[res.n++]={key(a,j,b),0};++inside;}
    }
    return res;
}
}
extern "C" int weighted76(const char*w,int*lo,int*hi,int rounds){
    using namespace weighted;
    for(int a=0;a<27;++a)for(int b=a+1;b<28;++b)for(int d=2;d<=5;++d)
    for(int k=1;k<d;++k)for(int p=0;p<=k;++p){
        int q=k-p,dir=direction(w,a,b,d,p,q);
        if(dir==2)continue;
        int ext,inside;Window win=window(w,a,b,d,p,q,ext,inside);
        if(!inside){if(dir==0||dir*ext<0)return 0;continue;}
        for(int s:{-1,1})if(!dir||s==dir){win.dir=s*ext;if(!clip(win,lo,hi))return 0;}
    }
    return 1;
}
