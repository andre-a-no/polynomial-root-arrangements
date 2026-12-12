#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using T=long double;using Vec=std::array<T,6>;using Root=std::array<T,7>;
struct Mark{T x=0;Vec dv{};};
int off(int d){return d*(15-d)/2;}
struct Gap{Vec v{};T gap=0;};
struct Target{
    std::array<int,28> seq{};
    explicit Target(const std::string& w){int used[7]{},i=0;for(char c:w){int d=c-'0';seq[i++]=off(d)+used[d]++;}}
    T eval(const Vec& log,Root& roots,std::vector<Gap>& out)const{
        T mx=*std::max_element(log.begin(),log.end()),sum=0;Vec g;std::array<Mark,28> z{};
        for(int i=0;i<6;i++)sum+=(g[i]=std::exp(log[i]-mx));for(T& h:g)h/=sum;
        for(int i=0;i<7;i++){
            if(i)z[i].x=z[i-1].x+g[i-1];if(i==6)z[i].x=1;
            roots[i]=z[i].x;for(int j=0;j<6;j++)z[i].dv[j]=g[j]*((j<i?1:0)-z[i].x);
        }
        for(int d=1;d<7;d++){
            int t=off(d-1),n=8-d;
            for(int j=0;j<n-1;j++){
                T l=z[t+j].x,h=z[t+j+1].x;if(h-l<1e-17L)return -1e20L;
                T x=(l+h)/2;
                for(int k=0;k<51;k++){
                    T s=0,hess=0;for(int i=0;i<n;i++){T a=1/(x-z[t+i].x);s+=a;hess+=a*a;}
                    if(s>0)l=x;else h=x;T next=x+s/hess;
                    if(next==x||h-l<3e-19L)break;
                    x=next>l&&next<h?next:(l+h)/2;
                }
                auto& node=z[off(d)+j];node.x=x;T mass=0;
                for(int i=0;i<n;i++){
                    T a=1/(x-z[t+i].x);a*=a;mass+=a;for(int k=0;k<6;k++)node.dv[k]+=a*z[t+i].dv[k];
                }
                for(T& a:node.dv)a/=mass;
            }
        }
        out.clear();T worst=1e20L;
        for(int i=0;i<27;i++){
            auto a=z[seq[i]],b=z[seq[i+1]];Gap row;T v=0;
            for(int k=0;k<6;k++){row.v[k]=b.dv[k]-a.dv[k];v+=row.v[k]*row.v[k];}
            T n=std::max<T>(1e-22L,std::sqrt(v));row.gap=(b.x-a.x)/n;
            for(T &p:row.v)p/=n;worst=std::min(worst,row.gap);out.push_back(row);
        }
        return worst;
    }
    bool solve(Vec log,Root& root)const{
        std::vector<Gap> rr;T best=eval(log,root,rr);T radius=.9L;
        for(int it=0;it<56;it++){
            if(best>1e-10L)return true;if(best<-1e15L||radius<2e-6)return false;
            Vec step{};T target=std::min<T>(.02L,std::max<T>(2e-6L,-best*.06L));
            std::vector<T> dual(rr.size());T lambda=std::max<T>(.000001L,.03L*std::pow(.66L,it));
            // Coordinate ascent in the dual of the quadratically regularized linearized feasibility problem.
            for(int sweep=0;sweep<60;sweep++)for(size_t i=0;i<rr.size();i++){
                auto& a=rr[i];T slack=target-a.gap-std::inner_product(a.v.begin(),a.v.end(),step.begin(),T(0))-lambda*dual[i];
                T t=std::max<T>(0,dual[i]+slack/(1+lambda)),delta=t-dual[i];dual[i]=t;
                for(int j=0;j<6;j++)step[j]+=delta*a.v[j];
            }
            T len=0;for(T a:step)len=std::max(len,std::abs(a));if(len<1e-12L)return false;
            T scale=std::min<T>(1,radius/len);
            auto loss=[&](const std::vector<Gap>& z){T v=0;for(auto a:z){T s=std::min<T>(0,a.gap-target);v+=s*s;}return v;};T old=loss(rr);bool moved=false;
            for(int k=0;k<7;k++,scale/=2){
                Vec next=log;for(int j=0;j<6;j++)next[j]+=scale*step[j];
                std::vector<Gap> then;T test=eval(next,root,then);if(test>1e-10L)return true;
                if(test>-1e15L&&loss(then)<old*(1-1e-8L)){log=next;rr=std::move(then);best=test;moved=true;break;}
            }
            radius=moved?std::min<T>(1.2L,radius*1.1L):radius*.27L;
        }
        return false;
    }
};
int main(int argc,char** argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string w;Root r;
    while(in>>w){for(auto& x:r)in>>x;Target t(w);Vec g;for(int j=0;j<6;j++)g[j]=std::log(r[j+1]-r[j]);
        if(t.solve(g,r)){out<<w;for(auto x:r)out<<" "<<std::llround(x*(1LL<<56));out<<"\n";out.flush();}}
}
