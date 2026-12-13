#ifndef ROLLE_SCALE
#define ROLLE_SCALE 1024
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>
namespace symmetric {
using Wide=__int128_t;
// The infinity marker exceeds every finite S*S/ratio bound for S <= 32768.
constexpr int S=ROLLE_SCALE,Inf=(1<<30)+65536,Bin[8][8]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1},{1,6,15,20,15,6,1},{1,7,21,35,35,21,7,1}};
struct Interval{int l,h;};
int key(int i,int j,int k){return (i*28+j)*28+k;}
int up(int64_t x,int64_t y){return int((x+y-1)/y);}
Interval point(int i,int a,int b,const int*lo,const int*hi){
    if(i==a)return {0,0};if(i==b)return {S,S};
    if(a<i&&i<b){int q=key(a,i,b);return {lo[q],hi[q]};}
    if(i<a){int q=key(i,a,b),l=lo[q],h=hi[q];return {h==S?-Inf:-up(S*h,S-h),-S*l/(S-l)};}
    int q=key(a,b,i),l=lo[q],h=hi[q];return {S*S/h,l?up(S*S,l):Inf};
}
bool put(int i,int a,int b,Interval z,int*lo,int*hi){
    int q,l,h;
    if(i==a||i==b)return z.l<=(i==a?0:S)&&(i==a?0:S)<=z.h;
    if(i<a){
        q=key(i,a,b);int u=-z.h,v=-z.l;
        l=int(int64_t(S)*u/(S+u));h=v==Inf?S:up(int64_t(S)*v,S+v);
    }else if(b<i){
        q=key(a,b,i);l=z.h==Inf?0:S*S/z.h;h=up(S*S,z.l);
    }else{q=key(a,i,b);l=z.l;h=z.h;}
    lo[q]=std::max(lo[q],l);hi[q]=std::min(hi[q],h);
    return lo[q]<=hi[q]&&lo[q]<S&&hi[q]>0;
}
struct Range{Wide l,h;};
struct Datum{bool active=false;Range face[8][7][2];};
bool clip(Interval& z,Wide left,Wide right,Wide target,int l,int h){
    if(std::max(left,right)<target)return false;
    int width=h-l;
    if(left<target)z.l=std::max(z.l,l+int((target-left)*width/(right-left)));
    if(right<target)z.h=std::min(z.h,h-int((target-right)*width/(left-right)));
    return z.l<=z.h;
}
bool chart(const char*w,const std::array<std::vector<int>,8>& roots,int a,int b,int*lo,int*hi){
    Interval pos[28];
    for(int j=0;j<28;++j){
        pos[j]=point(j,a,b,lo,hi);
        if(j)pos[j].l=std::max(pos[j].l,pos[j-1].l);
    }
    for(int j=26;j>=0;--j)pos[j].h=std::min(pos[j].h,pos[j+1].h);
    for(auto z:pos)if(z.l>z.h)return false;
    for(int marker:{a,b}){
        int origin=marker==a?0:S;Datum data[8]{};
        Range common[7]{};bool used[7]{};
        for(int n=1;n<=7;++n){
            auto& out=data[n];out.active=std::all_of(roots[n].begin(),roots[n].end(),[&](int j){return pos[j].l>=-25000&&pos[j].h<=25000;});
            if(!out.active)continue;
            Range whole[7]{};int deg=std::min(6,n);
            for(int mask=0;mask<1<<n;++mask){
                Wide e[7]{1};
                for(int j=0;j<n;++j){int k=roots[n][j];int x=((mask>>j&1)?pos[k].h:pos[k].l)-origin;
                    for(int t=std::min(j+1,deg);t>=1;--t)e[t]+=e[t-1]*x;
                }
                for(int d=1;d<=deg;++d){
                    Wide v=e[d]*(420/Bin[n][d]);Range& r=whole[d];
                    if(mask==0)r={v,v};else{r.l=std::min(r.l,v);r.h=std::max(r.h,v);}
                    for(int j=0;j<n;++j){
                        int right=(mask>>j)&1;Range& t=out.face[d][j][right];
                        if(mask==(right<<j))t={v,v};else{t.l=std::min(t.l,v);t.h=std::max(t.h,v);}
                    }
                }
            }
            for(int d=1;d<=deg;++d){
                if(!used[d]){common[d]=whole[d];used[d]=true;}
                else{common[d].l=std::max(common[d].l,whole[d].l);common[d].h=std::min(common[d].h,whole[d].h);}
            }
        }
        for(int d=1;d<=6;++d)if(used[d]){
            int s=(d%2?-1:1);
            for(int p:roots[d]){if(p==marker)s=0;else if(p>marker)s=-s;}
            if(s>=0)common[d].l=std::max(Wide(0),common[d].l);
            if(s<=0)common[d].h=std::min(Wide(0),common[d].h);
            if(common[d].l>common[d].h)return false;
        }
        Interval next[28];std::copy(pos,pos+28,next);
        for(int n=1;n<=7;++n)if(data[n].active)
            for(int d=1;d<=std::min(n,6);++d)
                for(int j=0;j<n;++j){
                    int k=roots[n][j];auto [l,h]=pos[k];
                    if(l==h)continue;
                    const Range *v=data[n].face[d][j];
                    if(!clip(next[k],v[0].h,v[1].h,common[d].l,l,h)
                        ||!clip(next[k],-v[0].l,-v[1].l,-common[d].h,l,h))return false;
                }
        std::copy(next,next+28,pos);
    }
    for(int j=0;j<28;++j)if(!put(j,a,b,pos[j],lo,hi))return false;
    return true;
}
}
extern "C" int symmetric76(const char*w,int*lo,int*hi,int rounds){
    using namespace symmetric;
    for(int a=0;a<26;++a)for(int b=a+1;b<27;++b)for(int c=b+1;c<28;++c){int q=key(a,b,c);if(lo[q]>hi[q]||lo[q]>=S||hi[q]<=0)return 0;}
    std::array<std::vector<int>,8> rs;
    for(int i=0;i<28;++i)rs[7-(w[i]-'0')].push_back(i);
    for(int n=1;n<=7;++n)assert(int(rs[n].size())==n);
    for(int n=7;n>=2;--n){
        int a=rs[n].front(),b=rs[n].back();
        if(!chart(w,rs,a,b,lo,hi))return 0;
        if(rounds>1)for(int j=1;j<n-1;++j)
            if(!chart(w,rs,a,rs[n][j],lo,hi)||!chart(w,rs,rs[n][j],b,lo,hi))return 0;
    }
    return 1;
}
