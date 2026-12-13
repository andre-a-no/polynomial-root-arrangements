// Numerical proposals in five normalized gaps of P'. Exact proofs are in heights_exact.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
using Num=double;
using Vec=std::array<Num,6>;
struct Value{Num y=0;Vec grad{};};
Value difference(const Value& a,const Value& b){
    Value v;v.y=a.y-b.y;
    for(int k=0;k<6;k++)v.grad[k]=a.grad[k]-b.grad[k];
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
    std::array<int,28> seq{};
    Target(const std::string& w){
        std::array<int,7> used{};int n=0;
        for(char c:w){int d=c-'0';seq[n++]=d*(15-d)/2+used[d]++;}
    }
    Inequalities evaluate(const Vec& logg,std::array<Num,7>& roots)const{
        Inequalities answer;std::array<Value,28> nodes;
        Vec widths{};Num z=*std::max_element(logg.begin(),logg.end()),total=0;
        for(int i=0;i<6;i++){widths[i]=std::exp(logg[i]-z);total+=widths[i];}
        for(double& h:widths)h/=total;
        for(int i=0;i<7;i++){
            if(i)nodes[i].y=nodes[i-1].y+widths[i-1];if(i==6)nodes[i].y=1;roots[i]=nodes[i].y;
            for(int j=0;j<6;j++)nodes[i].grad[j]=widths[j]*((j<i?1.:0.)-nodes[i].y);
        }
        for(int d=0;d<6;d++){
            int n=7-d,off=d*(15-d)/2;Num x[7];for(int j=0;j<n;j++)x[j]=nodes[off+j].y;
            for(int k=0;k<n-1;k++){
                auto& v=nodes[off+n+k];v.y=critical(x,n,k);
                Num wt[7],sum=0;for(int j=0;j<n;j++){
                    Num t=v.y-x[j];if(t==0){answer.feasible=false;answer.merit=-1e30;return answer;}
                    wt[j]=1/(t*t);sum+=wt[j];}
                for(int j=0;j<n;j++)for(int h=0;h<6;h++)v.grad[h]+=wt[j]/sum*nodes[off+j].grad[h];
            }
        }
        for(int i=1;i<28;i++)answer.add(difference(nodes[seq[i]],nodes[seq[i-1]]));
        return answer;
    }
    bool solve(Vec gaps,std::array<Num,7>& r)const{
        auto loss=[](const Inequalities& sys,double margin){
            if(sys.merit< -1e20)return 1e99;
            double f=0;for(int i=0;i<sys.n;i++){double err=std::min(0.,sys.rows[i].y-margin);f+=err*err;}return f;
        };
        double ridge=.025;
        for(int iter=0;iter<65;iter++){
            auto sys=evaluate(gaps,r);if(sys.feasible)return true;
            if(sys.merit< -1e20||!sys.n)return false;
            double margin=std::clamp(-sys.merit*.02,1e-8,.008),current=loss(sys,margin);
            double H[6][7]{};
            for(int i=0;i<sys.n;i++){
                const auto& row=sys.rows[i];if(row.y>=margin)continue;
                for(int k=0;k<6;k++){
                    H[k][6]+=(margin-row.y)*row.grad[k];
                    for(int t=0;t<6;t++)H[k][t]+=row.grad[k]*row.grad[t];
                }
            }
            for(int i=0;i<6;i++)H[i][i]+=ridge;
            for(int k=0;k<6;k++){
                double pivot=H[k][k];for(int c=k;c<=6;c++)H[k][c]/=pivot;
                for(int i=0;i<6;i++)if(i!=k){
                    double mul=H[i][k];for(int c=k;c<=6;c++)H[i][c]-=mul*H[k][c];
                }
            }
            double m=0;for(int k=0;k<6;k++)m=std::max(m,std::abs(H[k][6]));
            if(m<1e-14)return false;
            bool progress=false;double alpha=std::min(1.,2.2/m);
            for(int trial=0;trial<8;trial++,alpha*=.5){
                Vec next=gaps;for(int k=0;k<6;k++)next[k]+=alpha*H[k][6];
                auto candidate=evaluate(next,r);if(candidate.feasible)return true;
                if(loss(candidate,margin)<current*(1.-1e-8)){
                    progress=true;gaps=next;ridge=std::max(1e-8,ridge*.6);break;
                }
            }
            if(!progress){ridge*=8;if(ridge>1e3)return false;}
        }
        return false;
    }
};

int main(int argc,char**argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string w;
    while(in>>w){std::array<double,7> r;for(double &a:r)in>>a;Vec logg;
        for(int i=0;i<6;i++)logg[i]=std::log(std::max(1e-17,r[i+1]-r[i]));
        Target target(w);if(!target.solve(logg,r))continue;
        out<<w;for(double x:r)out<<" "<<std::llround(x*1e15);out<<std::endl;}
}
