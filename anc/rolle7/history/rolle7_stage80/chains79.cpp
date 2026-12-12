#ifndef ROLLE_SCALE
#define ROLLE_SCALE 1024
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
constexpr int M=28,S=ROLLE_SCALE;
using Wide=__int128_t;
static int key(int a,int b,int c){return (a*M+b)*M+c;}
static int ceilDiv(int64_t a,int b){return int(std::min<int64_t>(S,a/b+(a%b>0)));}
struct Var{int k;bool flip;};
struct Range{int l,h;};
struct Box{
    int *lo,*hi;
    Range get(Var v)const{
        if(v.k<0)return {S,S};
        return v.flip?Range{S-hi[v.k],S-lo[v.k]}:Range{lo[v.k],hi[v.k]};
    }
    bool clip(Var v,int a,int b){
        if(v.k<0)return a<=S&&S<=b;
        int k=v.k;
        if(v.flip){int x=S-b;b=S-a;a=x;}
        lo[k]=std::max(lo[k],a);hi[k]=std::min(hi[k],b);
        return lo[k]<=hi[k]&&lo[k]<S&&hi[k]>0;
    }
};
static bool product(Box z,Var x,Var a,Var b){
    auto [al,ah]=z.get(a);auto [bl,bh]=z.get(b);
    if(!z.clip(x,int64_t(al)*bl/S,ceilDiv(int64_t(ah)*bh,S)))return false;
    auto [xl,xh]=z.get(x);
    return bh&&ah&&z.clip(a,std::min<int64_t>(S,int64_t(xl)*S/bh),bl?ceilDiv(int64_t(xh)*S,bl):S)&&z.clip(b,std::min<int64_t>(S,int64_t(xl)*S/ah),al?ceilDiv(int64_t(xh)*S,al):S);
}
static bool chains(Box z){
    for(int a=0;a<M;++a)for(int b=a+1;b<M;++b)for(int c=b+1;c<M;++c)for(int d=c+1;d<M;++d){
        if(!product(z,{key(a,b,d),false},{key(a,b,c),false},{key(a,c,d),false}))return false;
        if(!product(z,{key(a,c,d),true},{key(a,b,d),true},{key(b,c,d),true}))return false;
    }
    return true;
}
struct Equation{std::array<Var,7> left,right;int nl=0,nr=0;Var t;int sign[6]{};int degree;};
static bool linear(Box z,const Equation& e){
    int a=0,A=0,b=0,B=0;
    for(int j=0;j<e.nl;++j){auto u=z.get(e.left[j]);a+=u.l;A+=u.h;}
    for(int j=0;j<e.nr;++j){auto u=z.get(e.right[j]);b+=u.l;B+=u.h;}
    if(e.sign[1]<=0&&!z.clip(e.t,int(int64_t(S)*a/(a+B)),S))return false;
    if(e.sign[1]>=0&&!z.clip(e.t,0,ceilDiv(int64_t(S)*A,A+b)))return false;
    auto t=z.get(e.t);
    for(int s:{-1,1}){
        if(s*e.sign[1]<0)continue;
        int x=s==1?t.l:t.h;
        int ca=s*(S-x),cb=-s*x;
        int64_t top=int64_t(ca)*(ca>=0?A:a)+int64_t(cb)*(cb>=0?B:b);
        if(top<0)return false;
        for(int side=0;side<2;++side){
            int c=side?cb:ca;if(!c)continue;
            for(int j=0;j<(side?e.nr:e.nl);++j){
                Var v=side?e.right[j]:e.left[j];auto u=z.get(v);
                if(c>0){if(!z.clip(v,u.h-ceilDiv(top,c),S))return false;}
                else if(!z.clip(v,0,u.l+ceilDiv(top,-c)))return false;
                // The next bound uses the original maximum. Reductions here
                // preserve the maximizing endpoint for this fixed sign.
            }
        }
        // New endpoints can only tighten the precomputed opposite-sign sum;
        // retaining the original aggregates for the other sign is an outer bound.
        // Each coordinate's original extremum must also be retained there.
        if(!s)break;
        a=A=b=B=0;
        for(int j=0;j<e.nl;++j){auto v=z.get(e.left[j]);a+=v.l;A+=v.h;}
        for(int j=0;j<e.nr;++j){auto v=z.get(e.right[j]);b+=v.l;B+=v.h;}
    }
    return true;
}
static void symmetric(Box z,const std::array<Var,7>& v,int n,Wide* low,Wide* high){
    low[0]=high[0]=1;
    for(int i=0;i<n;++i){auto u=z.get(v[i]);for(int j=std::min(i+1,5);j>=1;--j){low[j]+=low[j-1]*u.l;high[j]+=high[j-1]*u.h;}}
}
static bool higher(Box z,const Equation& e){
    Wide a[6]{},A[6]{},b[6]{},B[6]{};
    symmetric(z,e.left,e.nl,a,A);symmetric(z,e.right,e.nr,b,B);
    for(int k=2;k<=e.degree;++k){
        auto t=z.get(e.t);int l=S+1,h=-1;const int n=std::min(8,std::max(1,t.h-t.l));
        for(int cell=0;cell<n;++cell){
            int u=t.l+cell*(t.h-t.l)/n,v=t.l+(cell+1)*(t.h-t.l)/n;
            Wide ul[6]{1},uh[6]{1},vl[6]{1},vh[6]{1};
            for(int i=1;i<=k;++i){ul[i]=ul[i-1]*u;uh[i]=uh[i-1]*v;vl[i]=vl[i-1]*(S-v);vh[i]=vh[i-1]*(S-u);}
            Wide low=0,high=0;
            for(int j=std::max(0,k-e.nl);j<=std::min(k,e.nr);++j){
                Wide small=a[k-j]*b[j]*ul[j]*vl[k-j],big=A[k-j]*B[j]*uh[j]*vh[k-j];
                if(j%2){low-=big;high-=small;}else{low+=small;high+=big;}
            }
            if((e.sign[k]>=0&&high<0)||(e.sign[k]<=0&&low>0))continue;
            l=std::min(l,u);h=std::max(h,v);
        }
        if(!z.clip(e.t,l,h))return false;
    }
    return true;
}
int reciprocal(const char* word,int* lo,int* hi,int rounds,int useChains){
    int roots[8][7]{},cnt[8]{},sign[8][M]{};
    for(int i=0;i<M;++i){int n=7-(word[i]-'0');assert(n>=1&&n<=7&&cnt[n]<n);roots[n][cnt[n]++]=i;}
    for(int n=1;n<=7;++n){assert(cnt[n]==n);for(int i=0;i<M;++i){
        int s=1;for(int j=0;j<n;++j){if(roots[n][j]==i)s=0;else if(roots[n][j]>i)s=-s;}sign[n][i]=s;}}
    std::array<Equation,M*7> eq{};int count=0;
    for(int n=2;n<=7;++n)for(int y=0;y<M;++y){
        int l=-1,r=M;for(int j=0;j<n;++j){int x=roots[n][j];if(x<y)l=x;else if(x>y)r=std::min(x,r);}
        if(l<0||r==M)continue;
        auto& e=eq[count++];e.t={key(l,y,r),false};
        for(int j=0;j<n;++j){int x=roots[n][j];if(x<=l)e.left[e.nl++]={x==l?-1:key(x,l,y),true};if(x>=r)e.right[e.nr++]={x==r?-1:key(y,r,x),false};}
        int own=sign[n][y]==0;e.degree=std::min(ROLLE_SCALE>262144?2:3,n-own-1);int denom=e.nr%2?-1:1;
        for(int k=1;k<=e.degree;++k)e.sign[k]=denom*sign[n-k-own][y];
    }
    Box z{lo,hi};
    for(int iter=0;iter<rounds;++iter){
        for(int i=0;i<count;++i)if(!linear(z,eq[i])||!higher(z,eq[i]))return false;
        if(useChains&&!chains(z))return false;
    }
    return true;
}
