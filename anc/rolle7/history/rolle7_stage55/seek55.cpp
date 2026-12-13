#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <random>
#include <string>
#include <vector>
using T=long double;using Shape=std::array<T,4>;using Qroots=std::array<T,6>;
T critical(const T* r,int n,int j){
    T a=r[j],b=r[j+1];
    for(int k=0;k<48;k++){T z=(a+b)/2,v=0;for(int i=0;i<n;i++)v+=1/(z-r[i]);if(v>0)a=z;else b=z;}return (a+b)/2;
}
struct Search{
    std::array<int,21> idx{},pos{},fixed{},ispos{},qs{},ss{};int nf=0;
    explicit Search(const std::string& w){
        int seen[7]{},q=0,p=0,k=0;int off[7]={0,15,0,5,9,12,14};
        for(char c:w){
            int d=c-'0';if(!d){p++;continue;}
            idx[k]=off[d]+seen[d]++;pos[k]=(7-p)%2?-1:1;
            if(d==1){q++;qs[q-1]=k;}else{fixed[nf]=k;ispos[nf]=(6-q)%2?-1:1;nf++;}
            k++;
        }
    }
    T eval(Shape g,Qroots& success)const{
        T sg=0,m=*std::max_element(g.begin(),g.end());for(T& h:g){h=std::exp(h-m);sg+=h;}
        std::array<T,21> x{};for(int i=0;i<4;i++)x[i+1]=x[i]+g[i]/sg;x[4]=1;
        if(*std::min_element(g.begin(),g.end())/sg<1.e-10L)return -10;
        int off=0;for(int n=5;n>1;n--){for(int j=0;j<n-1;j++)x[off+n+j]=critical(x.data()+off,n,j);off+=n;}
        std::array<T,6> poly{};poly[0]=1;
        for(int i=0;i<5;i++){for(int k=i+1;k>0;k--)poly[k]=poly[k-1]-x[i]*poly[k];poly[0]*=-x[i];}
        std::array<T,6> cg{},cj{};for(int k=0;k<6;k++){cg[k]=poly[k]/(k+1);cj[k]=cg[k]/(k+2);}
        auto G=[&](T u){T z=0;for(int j=5;j>=0;j--)z=z*u+cg[j];return z*u;};
        auto J=[&](T u){T z=0;for(int j=5;j>=0;j--)z=z*u+cj[j];return z*u*u;};
        std::array<T,21> r{},y{};T lo=-1,hi=1,violation=0;
        for(int i=0;i<15;i++){
            int p=fixed[i];T a=x[idx[p]];r[p]=a;y[p]=J(a);
            if(i)violation=std::max(violation,r[fixed[i-1]]-a);
            if(ispos[i]>0)hi=std::min(hi,G(a));else lo=std::max(lo,G(a));
        }
        T score=violation*4+std::max<T>(0,lo-hi)*150;
        for(int i=0;i<15;i++)for(int j=i+1;j<15;j++){
            int a=fixed[i],b=fixed[j];if(pos[a]==pos[b]||r[b]-r[a]<1.e-13L)continue;
            T slope=(y[b]-y[a])/(r[b]-r[a]);if(pos[b]>0)hi=std::min(hi,slope);else lo=std::max(lo,slope);
        }
        if(score>0||lo>=hi)return -(score+std::max<T>(0,lo-hi)*150+1.e-10L);
        T best=-1e30L;
        for(int turn=0;turn<30;turn++){
            T alpha=(lo+hi)/2;
            for(int j=0;j<6;j++){
                T a=j?x[j-1]:-.5L,b=j<5?x[j]:1.5L;bool inc=j%2;
                for(int k=0;k<45;k++){T z=(a+b)/2;if((G(z)<alpha)==inc)a=z;else b=z;}
                r[qs[j]]=(a+b)/2;y[qs[j]]=J(r[qs[j]]);
            }
            T lower=1,upper=1,margin=1;
            for(int i=0;i<20;i++)for(int j=i+1;j<21;j++)if(pos[i]!=pos[j]){
                T delta=(y[j]-y[i])-alpha*(r[j]-r[i]);T sig=pos[j]*delta;
                margin=std::min(margin,sig/std::max<T>(r[j]-r[i],1.e-15L));
                if(pos[j]<0)lower=std::min(lower,sig);else upper=std::min(upper,sig);
            }
            best=std::max(best,margin);if(margin>1.e-18L){for(int j=0;j<6;j++)success[j]=r[qs[j]];return 1;}
            if(lower<upper)lo=alpha;else hi=alpha;
        }return std::min<T>(-1.e-16L,150*best);
    }
};
int main(int argc,char** argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string w;int trials=std::stoi(argv[3]),used=0;
    while(in>>w){
        std::array<T,6> q;for(auto& x:q)in>>x;Shape g;std::array<T,5>s;
        for(int i=0;i<5;i++)s[i]=critical(q.data(),6,i);
        for(int i=0;i<4;i++)g[i]=std::log(std::max<T>(s[i+1]-s[i],1.e-14L));Search seek(w);
        std::mt19937_64 rng((uint64_t)used++*1234777+551991);std::normal_distribution<double> gauss;
        Qroots result;T best=seek.eval(g,result),radius=.75;
        for(int turn=0;turn<trials&&best<1;turn++){
            auto z=g;
            if(turn%5<3){int a=turn%4;z[a]+=radius*((turn/4)%2?-1:1);}
            else for(T& a:z)a+=radius*gauss(rng);
            T merit=seek.eval(z,result);
            if(merit>best){best=merit;g=z;radius=std::min<T>(1.5,radius*1.08L);}else radius*=.979;
        }
        if(best==1){out<<w;for(T x:result)out<<" "<<std::llround((x-result[0])/(result[5]-result[0])*(1LL<<48));out<<"\n";out.flush();}
    }
}
