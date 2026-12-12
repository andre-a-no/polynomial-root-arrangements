#ifndef ROLLE_SCALE
#define ROLLE_SCALE 1024
#endif
#include "symmetric76.cpp"
#include <numeric>
namespace moment {
using W=__int128_t;
using Region=symmetric::Interval;
constexpr int S=ROLLE_SCALE, K=420;
struct Range {W lo,hi;};
struct Layer {int n=0,id[7]{};};
int64_t power(int x,int n){int64_t a=1;while(n--)a*=x;return a;}
Range moment_range(const Region*z,int n,int k){
    int sum=0,need=0;for(int j=0;j<n;++j){sum+=z[j].l;need+=z[j].h;}
    if(sum>0||need<0)return {1,0};
    Range v{};int64_t slope[7];int order[7];
    for(int bound=0;bound<2;++bound){
        W base=0;for(int i=0;i<n;++i){
            int l=z[i].l,h=z[i].h,m=(l+h)/2;
            bool chord=(k!=3||l>=0)?bound==1:bound==0;
            if(chord){
                int64_t a=0;
                for(int t=0;t<k;++t)a+=power(l,t)*power(h,k-1-t);
                slope[i]=a;base+=W(power(l,k-1))*l;
            }else{
                slope[i]=k*power(m,k-1);
                base+=W(power(m,k-1))*m+W(slope[i])*(l-m);
            }
            order[i]=i;
        }
        std::sort(order,order+n,[&](int i,int j){return bound?slope[i]>slope[j]:slope[i]<slope[j];});
        int left=-sum;
        for(int p=0;p<n&&left;++p){
            int i=order[p],d=std::min(left,z[i].h-z[i].l);base+=W(d)*slope[i];left-=d;
        }
        if(bound)v.hi=base;else v.lo=base;
    }
    return v;
}
struct Limits {Range second,third,fourth;int rlo,rhi;};
void intersect(Range&z,Range t){if(t.lo>z.lo)z.lo=t.lo;if(t.hi<z.hi)z.hi=t.hi;}
Range quantity(const Region*z,int n,int k,const Limits& lim){
    Range t=moment_range(z,n,k);
    if(t.lo>t.hi)return t;
    int factor=1;
    if(k==2)factor=n*(n-1);
    if(k==3)factor=symmetric::Bin[n][3];
    if(k==4){
        int c=n*(n-1)/2;
        W a=W(2*c*c)*lim.rlo*lim.rlo*lim.rlo*lim.rlo;
        W b=W(2*c*c)*lim.rhi*lim.rhi*lim.rhi*lim.rhi;
        t.lo-=b;t.hi-=a;factor=symmetric::Bin[n][4];
    }
    if(!factor)return t.lo<=0&&0<=t.hi?Range{0,0}:Range{1,0};
    t.lo*=K/factor;t.hi*=K/factor;return t;
}
bool compatible(const Region*z,int n,const Limits&limits){
    for(int k=2;k<=4;++k){
        Range q=quantity(z,n,k,limits);if(q.lo>q.hi)return false;
        if(n<k)continue;
        const Range& all=k==2?limits.second:k==3?limits.third:limits.fourth;
        if(q.hi<all.lo||q.lo>all.hi)return false;
    }
    return true;
}
bool chart(int center,int other,int left5,int right5,const Layer*layers,int*lo,int*hi,bool refine){
    int a=std::min(center,other),b=std::max(center,other),shift=center==a?0:S;
    Region x[28];for(int i=0;i<28;++i){
        auto t=symmetric::point(i,a,b,lo,hi);x[i]={t.l-shift,t.h-shift};
        if(i<center)x[i].h=std::min(0,x[i].h);
        if(i>center)x[i].l=std::max(0,x[i].l);
    }
    int rl=std::max({0,x[right5].l,-x[left5].h}),rh=std::min(x[right5].h,-x[left5].l);
    if(rl>rh||rh<=0)return false;
    if(rh>12000)return true;
    W infinity=W(1)<<115;
    Limits lim{{W(K)*rl*rl,W(K)*rh*rh},{-infinity,infinity},{-infinity,infinity},rl,rh};
    for(int n=2;n<=7;++n){
        Region z[7];for(int i=0;i<n;++i){
            auto& t=x[layers[n].id[i]];t.l=std::max(t.l,-(n-1)*rh);t.h=std::min(t.h,(n-1)*rh);
            if(t.l>t.h)return false;z[i]=t;
        }
        auto two=quantity(z,n,2,lim);intersect(lim.second,two);
        if(n>=3)intersect(lim.third,quantity(z,n,3,lim));
        if(n>=4)intersect(lim.fourth,quantity(z,n,4,lim));
        if(two.lo>two.hi||lim.second.lo>lim.second.hi||lim.third.lo>lim.third.hi||lim.fourth.lo>lim.fourth.hi)return false;
    }
    int low=rl,high=rh;
    while(low<high){int m=(low+high+1)/2;if(W(m)*m*K<=lim.second.lo)low=m;else high=m-1;}
    rl=low;low=rl;high=rh;
    while(low<high){int m=(low+high)/2;if(W(m)*m*K>=lim.second.hi)high=m;else low=m+1;}
    rh=low;lim.rlo=rl;lim.rhi=rh;
    x[left5]={-rh,-rl};x[right5]={rl,rh};
    for(int n=2;n<=7;++n){
        Region z[7];for(int i=0;i<n;++i)z[i]=x[layers[n].id[i]];
        if(!compatible(z,n,lim))return false;
        if(refine)for(int i=0;i<n;++i){
            int L=z[i].l,H=z[i].h;
            for(int side=0;side<2;++side){
                int bad=side?H:L,good=side?L:H;
                if(side)z[i].l=H;else z[i].h=L;
                if(!compatible(z,n,lim)){
                    for(int t=0;t<5&&std::abs(good-bad)>1;++t){
                        int m=(bad+good)/2;if(side)z[i].l=m;else z[i].h=m;
                        if(compatible(z,n,lim))good=m;else bad=m;
                    }
                    if(side)H=bad;else L=bad;
                }
                z[i]={L,H};
            }
            x[layers[n].id[i]]=z[i];
        }
    }
    for(int i=0;i<28;++i)if(!symmetric::put(i,a,b,{x[i].l+shift,x[i].h+shift},lo,hi))return false;
    return true;
}
}
extern "C" int moments78(const char*w,int*lo,int*hi,int rounds){
    using namespace moment;Layer layers[8];
    for(int i=0;i<28;++i){int n=7-(w[i]-'0');layers[n].id[layers[n].n++]=i;}
    for(int n=1;n<=7;++n)assert(layers[n].n==n);
    int c=layers[1].id[0],a=layers[2].id[0],b=layers[2].id[1];
    for(int d=2;d<=7;++d)for(int j=0;j<d;++j)
        if(!chart(c,layers[d].id[j],a,b,layers,lo,hi,rounds>1||d<=3))return 0;
    return 1;
}
