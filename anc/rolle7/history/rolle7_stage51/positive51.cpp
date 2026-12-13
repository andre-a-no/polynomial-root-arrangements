#define FIBER_TARGET_LIBRARY
#include "fiber_target49.cpp"
#include <random>
struct Fit{
    std::string target,tail;std::array<bool,21> pos{};std::array<bool,15> plus{};
    std::string fixed;
    explicit Fit(std::string w):target(w){
        int n=0,m=0;int right=7,crit=6;
        for(char c:w){
            if(c=='0'){right--;continue;}
            if(c=='1')crit--;else{plus[m++]=crit%2==0;fixed+=char(c-2);}
            tail+=char(c-1);pos[n++]=right%2==0;
        }
    }
    T test(const Roots& s,Roots& proposal)const{
        auto layer=s;std::vector<Mark> fixedNodes;
        for(int d=0;d<5;d++){for(T x:layer)fixedNodes.emplace_back(x,d);if(d<4)layer=derivative(layer);}
        std::sort(fixedNodes.begin(),fixedNodes.end());std::string code;for(auto [x,d]:fixedNodes)code+=char('0'+d);
        if(code!=fixed)return -1e20L;
        T center=s[2];Roots poly{1};for(T r:s){Roots next(poly.size()+1);for(size_t i=0;i<poly.size();i++){next[i]-=(r-center)*poly[i];next[i+1]+=poly[i];}poly=next;}
        auto Q=[&](T x){x-=center;T h=0;for(int j=5;j>=0;j--)h=h*x+poly[j]/(j+1);return h*x;};
        T lo=-1e30L,hi=1e30L,minQ=1e30L,maxQ=-1e30L;
        for(int j=0;j<15;j++){
            T h=Q(fixedNodes[j].first);minQ=std::min(minQ,h);maxQ=std::max(maxQ,h);
            if(plus[j])hi=std::min(hi,h);else lo=std::max(lo,h);
        }
        if(!(lo<hi))return -1.-(lo-hi)/(maxQ-minQ);
        T a0=lo,b0=hi,best=-1e19L;
        // For each marker pair the derivative of the height difference w.r.t. the level is minus its width.
        for(int iter=0;iter<28;iter++){
            T alpha=(a0+b0)/2;Roots r;std::vector<Mark> marks;
            for(auto [x,d]:fixedNodes)marks.emplace_back(x,d+1);
            for(int k=0;k<6;k++){
                T a=k?s[k-1]:-4,b=k==5?5:s[k];
                for(int rep=0;rep<45;rep++){T m=(a+b)/2;if((Q(m)>alpha)==(k%2==0))a=m;else b=m;}
                r.push_back((a+b)/2);marks.emplace_back(r.back(),0);
            }
            std::sort(marks.begin(),marks.end());std::string v;for(auto [x,d]:marks)v+=char('0'+d);
            if(v!=tail)break;
            constexpr long double xx[]={.0694318442029737124L,.330009478207571868L,.669990521792428132L,.930568155797026288L};
            constexpr long double ww[]={.1739274225687269287L,.3260725774312730713L,.3260725774312730713L,.1739274225687269287L};
            std::array<T,20> gaps;
            for(int i=0;i<20;i++){T a=marks[i].first,h=marks[i+1].first-a,av=0;for(int t=0;t<4;t++)av+=ww[t]*product(r,a+xx[t]*h);gaps[i]=h*av;}
            T rise=1e30L,fall=1e30L;
            for(int i=0;i<20;i++){T sum=0;for(int j=i+1;j<21;j++){
                sum+=gaps[j-1];if(pos[i]==pos[j])continue;
                if(pos[j])rise=std::min(rise,sum);else fall=std::min(fall,-sum);
            }}
            T margin=std::min(rise,fall)/(maxQ-minQ);best=std::max(best,margin);
            if(margin>0){proposal=r;return margin;}
            if(rise<fall)b0=alpha;else a0=alpha;
        }
        return best;
    }
};
int main(int argc,char**argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string w;int attempts=0,found=0;
    std::mt19937_64 gen(511821);std::normal_distribution<double> normal(0,1);
    while(in>>w){
        Roots src(5);for(auto& x:src)in>>x;Fit fit(w);Roots prop;
        T best=fit.test(src,prop);std::array<T,4> logg;
        for(int i=0;i<4;i++)logg[i]=std::log(std::max<T>(1e-18L,src[i+1]-src[i]));
        T step=.045;
        for(int j=0;j<230&&prop.empty();j++){
            auto next=logg;for(auto& z:next)z+=normal(gen)*step;
            Roots s{0};for(T z:next)s.push_back(s.back()+std::exp(z));
            T span=s.back();for(auto& x:s)x/=span;
            T val=fit.test(s,prop);if(val>best){best=val;logg=next;step=std::min<T>(.55,step*1.12);}else step=std::max<T>(.001,step*.94);
        }
        if(!prop.empty()){
            T a=prop.front(),span=prop.back()-a;out<<w;for(T z:prop)out<<" "<<std::llround((z-a)/span*1000000000000.L);
            out<<std::endl;found++;
        }
        attempts++;
    }
    std::cerr<<attempts<<" optimized starts, "<<found<<" candidates\n";
}
