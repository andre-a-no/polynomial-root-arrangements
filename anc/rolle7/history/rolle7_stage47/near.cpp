// Numerical proposals only. The integer roots undergo a separate exact check.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
using R=long double;
using V=std::array<R,6>;
constexpr long long grid=1LL<<48;
constexpr int offset(int d){return d*(15-d)/2;}
struct Model {
    std::array<int,28> order{},layer{};
    explicit Model(const std::string& w){
        std::array<int,7> used{};
        for(int i=0;i<28;i++){layer[i]=w[i]-'0';order[i]=offset(layer[i])+used[layer[i]]++;}
    }
    struct Linear{std::array<V,27> rows{};std::array<R,27> slack{};R merit=1e8L;bool fits=true;int count=0;};
    Linear evaluate(const V& g,std::array<R,7>& roots)const{
        V lengths{};R total=0;R largest=*std::max_element(g.begin(),g.end());
        for(int i=0;i<6;i++){lengths[i]=std::exp(g[i]-largest);total+=lengths[i];}
        for(R&v:lengths)v/=total;
        std::array<R,28> x{};std::array<V,28> grad{};
        for(int i=1;i<7;i++)x[i]=x[i-1]+lengths[i-1];
        x[6]=1;
        for(int i=0;i<7;i++){
            roots[i]=x[i];
            for(int j=0;j<6;j++)grad[i][j]=lengths[j]*((j<i?1:0)-x[i]);
        }
        Linear result;
        for(int d=1;d<=6;d++){
            int n=8-d,base=offset(d-1),dest=offset(d);
            for(int k=0;k<n-1;k++){
                R a=x[base+k],b=x[base+k+1];
                for(int s=0;s<48;s++){
                    R m=(a+b)/2;if(m==a||m==b)break;
                    R sum=0;for(int j=0;j<n;j++)sum+=1/(m-x[base+j]);
                    if(sum>0)a=m;else b=m;
                }
                R m=(a+b)/2;x[dest+k]=m;R norm=0;
                for(int j=0;j<n;j++){
                    R dist=m-x[base+j];
                    if(dist==0){result.merit=-1e30L;result.fits=false;return result;}
                    R weight=1/(dist*dist);norm+=weight;
                    for(int t=0;t<6;t++)grad[dest+k][t]+=weight*grad[base+j][t];
                }
                for(R& v:grad[dest+k])v/=norm;
            }
        }
        for(int i=0;i<27;i++){
            int a=order[i],b=order[i+1];R y=x[b]-x[a];if(y<=0)result.fits=false;
            if(std::abs(layer[i]-layer[i+1])<2)continue;
            int k=result.count++;R size=0;
            for(int j=0;j<6;j++){R val=grad[b][j]-grad[a][j];result.rows[k][j]=val;size+=val*val;}
            size=std::max<R>(std::sqrt(size),1e-25L);
            for(R&v:result.rows[k])v/=size;
            result.slack[k]=y/size;result.merit=std::min(result.merit,result.slack[k]);
        }
        return result;
    }
    bool solve(V g,std::array<long long,7>& output)const{
        for(int it=0;it<32;it++){
            std::array<R,7> roots{};Linear l=evaluate(g,roots);
            if(l.fits){
                for(int j=0;j<7;j++)output[j]=std::llround(roots[j]*grid);
                return std::adjacent_find(output.begin(),output.end(),std::greater_equal<long long>())==output.end();
            }
            if(l.count==0)return false;
            V move{};R margin=std::clamp<R>(-l.merit*.2L,1e-8L,.025L);
            for(int rep=0;rep<90;rep++){
                int worst=-1;R gap=0;
                for(int k=0;k<l.count;k++){
                    R val=l.slack[k]-margin;for(int j=0;j<6;j++)val+=l.rows[k][j]*move[j];
                    if(val<gap){gap=val;worst=k;}
                }
                if(worst<0||gap>-1e-10L)break;
                for(int j=0;j<6;j++)move[j]-=gap*l.rows[worst][j];
            }
            R magnitude=0;for(R v:move)magnitude=std::max(magnitude,std::abs(v));
            if(magnitude<1e-15L)return false;
            R step=std::min<R>(1,1.3L/magnitude);bool progress=false;
            for(int trial=0;trial<8;trial++,step*=.5L){
                V next=g;for(int j=0;j<6;j++)next[j]+=step*move[j];
                std::array<R,7> rr;auto proposed=evaluate(next,rr);
                if(proposed.fits||proposed.merit>l.merit+1e-16L){g=next;progress=true;break;}
            }
            if(!progress)return false;
        }
        return false;
    }
};
#ifndef NEAR_LIBRARY
int main(int argc,char**argv){
    if(argc!=3)return 1;
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);
    std::string w,known;int dist,n=0,hits=0;
    while(in>>w>>dist>>known){
        std::array<R,7> roots{};for(R& x:roots)in>>x;
        V g;for(int j=0;j<6;j++)g[j]=std::log(roots[j+1]-roots[j]);
        std::array<long long,7> rounded;
        if(Model(w).solve(g,rounded)){out<<w;for(auto v:rounded)out<<" "<<v;out<<"\n";hits++;}
        if(++n%1000==0)out.flush();
    }
    std::cerr<<n<<" starting points, "<<hits<<" proposals\n";
}

#endif
