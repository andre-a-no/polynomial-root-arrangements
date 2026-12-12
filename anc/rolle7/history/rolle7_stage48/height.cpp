// Numerical proposals in five normalized gaps of P'. Exact proofs are in heights_exact.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
using Num=double;
using Vec=std::array<Num,5>;
struct Value{Num y=0;Vec grad{};};
Value difference(const Value& a,const Value& b){
    Value v;v.y=a.y-b.y;
    for(int k=0;k<5;k++)v.grad[k]=a.grad[k]-b.grad[k];
    return v;
}
struct Inequalities{
    std::array<Value,140> rows{};int n=0;Num merit=1e20;bool feasible=true;
    void add(Value v){
        feasible&=v.y>0;
        Num norm=std::max(1e-70,std::sqrt(std::inner_product(v.grad.begin(),v.grad.end(),v.grad.begin(),0.0)));
        v.y/=norm;for(auto &u:v.grad)u/=norm;
        if(v.y>.4)return;
        merit=std::min(merit,v.y);rows[n++]=v;
    }
};
constexpr int off(int d){return d*(13-d)/2;}
Num critical(const Num* x,int n,int k){
    Num a=x[k],b=x[k+1];
    for(int it=0;it<53;it++){
        Num m=(a+b)*.5;if(m==a||m==b)break;
        Num sum=0;for(int j=0;j<n;j++)sum+=1/(m-x[j]);
        if(sum>0)a=m;else b=m;
    }
    return (a+b)*.5;
}
struct Target{
    std::array<int,21> seq{};std::array<bool,21> positive{};
    Target(const std::string& w){
        int right=7,n=0;std::array<int,6> used{};
        for(char c:w)if(c=='0')right--;else{
            int d=c-'1',label=off(d)+used[d]++;seq[n++]=label;positive[label]=right%2==0;
        }
    }
    Inequalities evaluate(const Vec& logg,std::array<Num,6>& criticalRoots)const{
        Inequalities answer;std::array<Value,21> node{};Vec gap{};double sum=0;
        double max=*std::max_element(logg.begin(),logg.end());
        for(int i=0;i<5;i++){gap[i]=std::exp(logg[i]-max);sum+=gap[i];}
        for(double& g:gap)g/=sum;
        for(int i=1;i<6;i++)node[i].y=node[i-1].y+gap[i-1];
        node[5].y=1;
        for(int i=0;i<6;i++){
            criticalRoots[i]=node[i].y;
            for(int j=0;j<5;j++)node[i].grad[j]=gap[j]*((j<i?1.:0.)-node[i].y);
        }
        for(int d=1;d<=5;d++){
            int src=off(d-1),n=7-d;Num x[6];for(int i=0;i<n;i++)x[i]=node[src+i].y;
            for(int k=0;k<n-1;k++){
                Value& v=node[off(d)+k];v.y=critical(x,n,k);
                Num weights[6],norm=0;
                for(int j=0;j<n;j++){
                    Num delta=v.y-x[j];
                    if(delta==0){answer.feasible=false;answer.merit=-1e30;return answer;}
                    weights[j]=1/(delta*delta);norm+=weights[j];
                }
                for(int j=0;j<n;j++)for(int h=0;h<5;h++)v.grad[h]+=weights[j]/norm*node[src+j].grad[h];
            }
        }
        for(int i=1;i<21;i++)answer.add(difference(node[seq[i]],node[seq[i-1]]));
        std::array<int,21> order;std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int a,int b){return node[a].y<node[b].y;});
        std::array<Value,20> integral{};
        constexpr double positions[]={.06943184420297371,.33000947820757187,.6699905217924281,.9305681557970262};
        constexpr double weights[]={.17392742256872693,.32607257743127305,.32607257743127305,.17392742256872693};
        for(int j=0;j<20;j++){
            const auto &a=node[order[j]],&b=node[order[j+1]];auto width=difference(b,a);Value avg;
            for(int t=0;t<4;t++){
                double q=positions[t],z=a.y+q*width.y,product=1;Vec dp{};
                for(int k=0;k<6;k++){
                    double delta=z-node[k].y;
                    for(int h=0;h<5;h++)dp[h]=dp[h]*delta+product*(a.grad[h]+q*width.grad[h]-node[k].grad[h]);
                    product*=delta;
                }
                avg.y+=weights[t]*product;
                for(int h=0;h<5;h++)avg.grad[h]+=weights[t]*dp[h];
            }
            integral[j].y=width.y*avg.y;
            for(int h=0;h<5;h++)integral[j].grad[h]=width.y*avg.grad[h]+width.grad[h]*avg.y;
        }
        for(int a=0;a<20;a++){
            Value total;
            for(int b=a+1;b<21;b++){
                total.y+=integral[b-1].y;for(int h=0;h<5;h++)total.grad[h]+=integral[b-1].grad[h];
                if(positive[order[a]]==positive[order[b]])continue;
                auto constraint=total;
                if(!positive[order[b]]){constraint.y=-constraint.y;for(auto &x:constraint.grad)x=-x;}
                answer.add(constraint);
            }
        }
        return answer;
    }
    bool solve(Vec gaps,std::array<Num,6>& r)const{
        for(int iter=0;iter<38;iter++){
            auto sys=evaluate(gaps,r);if(sys.feasible)return true;
            if(!sys.n||sys.merit < -1e15)return false;
            Vec step{};double margin=std::clamp(-sys.merit*.10,1e-7,.015);
            for(int rep=0;rep<110;rep++){
                int id=-1;double worst=-1e-9;
                for(int k=0;k<sys.n;k++){
                    const auto &v=sys.rows[k];double a=v.y-margin+std::inner_product(step.begin(),step.end(),v.grad.begin(),0.);
                    if(a<worst){worst=a;id=k;}
                }
                if(id<0)break;
                for(int h=0;h<5;h++)step[h]-=worst*sys.rows[id].grad[h];
            }
            double m=0;for(double u:step)m=std::max(m,std::abs(u));if(m<1e-14)return false;
            double mult=std::min(1.0,1.8/m);bool accepted=false;
            for(int trial=0;trial<8;trial++,mult*=.5){
                Vec next=gaps;for(int h=0;h<5;h++)next[h]+=mult*step[h];
                auto test=evaluate(next,r);
                if(test.feasible)return true;
                if(test.merit>sys.merit+1e-12){gaps=next;accepted=true;break;}
            }
            if(!accepted)return false;
        }
        return false;
    }
};
#ifndef HEIGHT48_LIBRARY
int main(int argc,char** argv){
    if(argc!=3)return 2;
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string word,neighbour;int distance;
    int seen=0,hits=0;
    while(in>>word>>distance>>neighbour){
        std::array<double,7> root{};for(double &s:root)in>>s;
        std::array<double,6> r{};
        if(distance==0)std::copy_n(root.begin(),6,r.begin());
        else for(int j=0;j<6;j++)r[j]=critical(root.data(),7,j);
        Vec g;for(int j=0;j<5;j++)g[j]=std::log(r[j+1]-r[j]);
        if(Target(word).solve(g,r)){
            out<<word;for(auto x:r)out<<" "<<std::llround(x*(1LL<<46));out<<"\n";out.flush();hits++;
        }
        seen++;
    }
    std::cerr<<seen<<" height searches, "<<hits<<" proposals\n";
}
#endif
