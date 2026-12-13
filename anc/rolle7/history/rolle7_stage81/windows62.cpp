#ifndef ROLLE_SCALE
#define ROLLE_SCALE 1024
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>
using Wide=__int128_t;
constexpr int N=28,S=ROLLE_SCALE,points=7;
constexpr int weights[points]={41,216,27,272,27,216,41};
struct Interval{Wide l,h;};
Interval times(Interval a,Interval b){
    Wide vals[4]{a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return {*std::min_element(vals,vals+4),*std::max_element(vals,vals+4)};
}
struct Factor{int key,type;};
struct Window{std::vector<Factor> factors;int direction;};
int key(int a,int b,int c){return (a*N+b)*N+c;}
int affine(int kind,int t,int param){
    if(kind==0)return t*S-6*param;                  // interior root
    if(kind==1)return (6-t)*param+t*S;              // left external root
    return (6-t)*S+t*(S-param);                     // right external root
}
#ifdef ROLLE62_EXACT
#include "corner62.inc"
#else
bool prune(const Window& win,int* lower,int* upper){
    const int n=win.factors.size();int lows[6],highs[6];
    for(int i=0;i<n;++i){
        auto f=win.factors[i];lows[i]=f.key>=0?lower[f.key]:(f.type==1?0:S);
        highs[i]=f.key>=0?upper[f.key]:lows[i];
    }
    Wide upperAt[6][2]{},bottom=0,top=0;
    for(int t=0;t<points;++t){
        Interval vals[6],prefix[7],suffix[7];int at[6][2];
        prefix[0]={1,1};suffix[n]={1,1};
        for(int i=0;i<n;++i){
            at[i][0]=affine(win.factors[i].type,t,lows[i]);at[i][1]=affine(win.factors[i].type,t,highs[i]);
            vals[i]={std::min(at[i][0],at[i][1]),std::max(at[i][0],at[i][1])};
            prefix[i+1]=times(prefix[i],vals[i]);
        }
        for(int i=n-1;i>=0;--i)suffix[i]=times(suffix[i+1],vals[i]);
        int w=weights[t]*win.direction;
        top+=w*(w>0?prefix[n].h:prefix[n].l);bottom+=w*(w>0?prefix[n].l:prefix[n].h);
        for(int i=0;i<n;++i)if(lows[i]<highs[i]){
            Interval rest=times(prefix[i],suffix[i+1]);
            for(int side=0;side<2;++side){
                int c=w*at[i][side];upperAt[i][side]+=c*(c>=0?rest.h:rest.l);
            }
        }
    }
    if(top<0)return false;
    if(bottom>=0)return true;
    for(int i=0;i<n;++i)if(lows[i]<highs[i]){
        Wide a=upperAt[i][0],b=upperAt[i][1];if(a<0&&b<0)return false;
        int k=win.factors[i].key,width=highs[i]-lows[i];
        if(a<0)lower[k]=std::max(lower[k],lows[i]+int((-a*width)/(b-a)));
        if(b<0)upper[k]=std::min(upper[k],highs[i]-int((-b*width)/(a-b)));
        if(lower[k]>upper[k])return false;
    }
    return true;
}
#endif
bool makeWindows(const char* word,std::vector<Window>& windows){
    for(int n=2;n<=6;++n){
        std::vector<int> xs;int signs[N];
        for(int i=0;i<N;++i){
            if(word[i]-'0'==7-n)xs.push_back(i);
            if(word[i]-'0'==6-n)signs[i]=0;
            else{int s=1;for(int j=i+1;j<N;++j)if(word[j]-'0'==6-n)s=-s;signs[i]=s;}
        }
        assert(xs.size()==static_cast<unsigned>(n));
        for(int a=0;a<N;++a)for(int b=a+1;b<N;++b){
            if(signs[a]==signs[b]&&signs[a])continue;
            Window win;int ext=1,inside=0;
            for(int x:xs){
                if(x<=a)win.factors.push_back({x<a?key(x,a,b):-1,1});
                else if(x>=b){win.factors.push_back({x>b?key(a,b,x):-1,2});ext=-ext;}
                else{win.factors.push_back({key(a,x,b),0});++inside;}
            }
            int diff=signs[b]-signs[a];
            if(!inside){
                if(diff*ext<=0)return 0;
                continue;
            }
            if(diff>=0){win.direction=ext;windows.push_back(win);}
            if(diff<=0){win.direction=-ext;windows.push_back(win);}
        }
    }
    return true;
}
extern "C" int windows62(const char* word,const int* distances,int* lower,int* upper,int rounds){
    for(int a=0;a<N;++a)for(int b=a+1;b<N;++b)for(int c=b+1;c<N;++c){
        int l1=std::max(0,-distances[b*N+a]),h1=distances[a*N+b],l2=std::max(0,-distances[c*N+b]),h2=distances[b*N+c];
        if(h1<=0||h2<=0||l1>h1||l2>h2)return 0;
        int k=key(a,b,c);lower[k]=S*l1/(l1+h2);upper[k]=(S*h1+h1+l2-1)/(h1+l2);
    }
    std::vector<Window> windows;
    if(!makeWindows(word,windows))return 0;
    for(int it=0;it<rounds;++it)for(const auto&w:windows)if(!prune(w,lower,upper))return 0;
    return 1;
}
