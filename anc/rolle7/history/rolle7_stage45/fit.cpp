// Directed numerical search. Only exact certificates from certify_new.py count.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
using R=long double;using X=std::array<R,4>;
constexpr long long D=1LL<<42;
constexpr int offset(int d){return d*(13-d)/2;}
struct Evaluation{R score,threshold;};
Evaluation evaluate(const X& x,const std::array<int,21>& order,unsigned mask){
    std::array<R,6> r={0,x[0],x[1],x[2],x[3],1};
    R ming=1,maxg=0;
    for(int j=0;j<5;j++){R g=r[j+1]-r[j];if(g<=0)return {-2+std::min<R>(0,g),0};ming=std::min(ming,g);maxg=std::max(maxg,g);}
    bool clustered=ming*500<maxg;
    std::array<R,21> point{};
    std::array<R,7> c{};c[0]=1;
    for(int j=0;j<6;j++){
        point[j]=r[j];
        for(int k=j+1;k>0;k--)c[k]=c[k-1]-(r[j]-0.5L)*c[k];
        c[0]*=0.5L-r[j];
    }
    for(int d=1;d<=5;d++){
        int n=6-d;
        for(int j=0;j<=n;j++)c[j]=c[j+1]*(j+1);
        for(int k=0;k<n;k++){
            R a=point[offset(d-1)+k],b=point[offset(d-1)+k+1];
            int sign=(n-k-1)%2?-1:1;
            for(int step=0;step<35;step++){
                R m=(a+b)/2,y=0;
                if(clustered){
                    std::array<R,7> h{};h[0]=1;
                    for(int i=0;i<6;i++){R delta=m-r[i];for(int j=std::min(d,i+1);j>=1;j--)h[j]=h[j]*delta+h[j-1];h[0]*=delta;}
                    y=h[d];
                }else{for(int j=n;j>=0;j--)y=y*(m-.5L)+c[j];}
                if(sign*y>0)b=m;else a=m;
            }
            point[offset(d)+k]=(a+b)/2;
        }
    }
    std::array<int,21> indices{},rank{};
    for(int i=0;i<21;i++)indices[i]=i;
    std::sort(indices.begin(),indices.end(),[&](int a,int b){return point[a]<point[b];});
    std::array<R,21> h{};
    int weights[7]={41,216,27,272,27,216,41};
    for(int j=0;j<21;j++){
        rank[indices[j]]=j;if(j==0)continue;
        R a=point[indices[j-1]],b=point[indices[j]],val=0;
        for(int k=0;k<=6;k++){
            R z=1,t=a+(b-a)*k/6;for(R ri:r)z*=t-ri;val+=weights[k]*z;
        }
        h[j]=h[j-1]+val*(b-a)/840;
    }
    R pos=2,neg=-2,score=2;
    for(int i=0;i<21;i++){
        R y=h[rank[order[i]]];
        if((mask>>i)&1)pos=std::min(pos,y);else neg=std::max(neg,y);
        if(i)score=std::min(score,point[order[i]]-point[order[i-1]]);
    }
    R spread=*std::max_element(h.begin(),h.end())-*std::min_element(h.begin(),h.end());
    score=std::min(score,(pos-neg)/std::max<R>(spread,1e-32L));
    return {score,(pos+neg)/2};
}
int main(int argc,char**argv){
    if(argc!=4)return 2;std::ifstream in(argv[1]);std::ofstream out(argv[2]);int steps=std::stoi(argv[3]);
    std::string tail,word;unsigned mask;int attempts=0,proposals=0;
    while(in>>tail>>mask>>word){
        std::array<int,6> ord{};std::array<int,21> order{};
        for(int j=0;j<21;j++){int d=tail[j]-'0';order[j]=offset(d)+ord[d]++;}
        X center,width;for(int j=0;j<4;j++){int l,h;in>>l>>h;center[j]=R(l+h)/131072;width[j]=R(h-l)/65536;}
        attempts++;
        struct Item {R val;X x;};
        auto mk=[&](X x){return Item{evaluate(x,order,mask).score,x};};
        std::array<Item,5> pts;pts[0]=mk(center);
        for(int j=0;j<4;j++){X x=center;x[j]+=std::max<R>(width[j]*0.55L,1e-7L);pts[j+1]=mk(x);}
        for(int iter=0;iter<=steps;iter++){
            std::sort(pts.begin(),pts.end(),[](auto&a,auto&b){return a.val>b.val;});
            if(pts[0].val>0){
                X exact;std::array<long long,4> ri{};
                for(int i=0;i<4;i++){ri[i]=std::llround(pts[0].x[i]*D);exact[i]=R(ri[i])/D;}
                auto ev=evaluate(exact,order,mask);
                if(ev.score>0){out<<word<<" 0";for(auto a:ri)out<<" "<<a;out<<" "<<D<<" "<<std::scientific<<std::setprecision(21)<<ev.threshold<<"\n";proposals++;break;}
            }
            if(iter==steps)break;
            X mid{};for(int i=0;i<4;i++)for(int j=0;j<4;j++)mid[j]+=pts[i].x[j]/4;
            auto along=[&](R f){X v;for(int j=0;j<4;j++)v[j]=mid[j]+f*(mid[j]-pts[4].x[j]);return mk(v);};
            Item trial=along(1);
            if(trial.val>pts[0].val){Item e=along(2);pts[4]=e.val>trial.val?e:trial;}
            else if(trial.val>pts[3].val)pts[4]=trial;
            else{
                Item t=along(trial.val>pts[4].val?.5L:-.5L);
                if(t.val>std::max(trial.val,pts[4].val))pts[4]=t;
                else for(int i=1;i<5;i++){X v;for(int j=0;j<4;j++)v[j]=(pts[0].x[j]+pts[i].x[j])/2;pts[i]=mk(v);}
            }
        }
    }
    std::cerr<<attempts<<" targets, "<<proposals<<" proposals\n";
}
