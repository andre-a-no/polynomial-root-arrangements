#define main fiber_sampling_main
#include "fiber49.cpp"
#undef main
struct Aim{
    std::string word,tail;
    std::array<bool,21> positive{};
    explicit Aim(std::string s):word(s){
        int pending=7;
        for(char c:s){
            if(c=='0')pending--;
            else{positive[tail.size()]=pending%2==0;tail.push_back(char(c-1));}
        }
    }
};
bool one_fiber(const Aim& aim,const Roots& source,std::ostream& out){
    std::vector<Mark> fixed;auto roots=derivative(source);Roots peaks=roots;
    for(int k=1;k<=5;k++){
        for(auto v:roots)fixed.push_back({v,k});
        if(k<5)roots=derivative(roots);
    }
    std::sort(fixed.begin(),fixed.end());
    std::string order;for(auto [z,k]:fixed)order+=char('0'+k);
    std::string expected;std::vector<int> before;int zeros=0;
    for(char c:aim.tail)if(c=='0')zeros++;else{expected+=c;before.push_back(zeros);}
    if(order!=expected)return false;
    T lo=-1e30L,hi=1e30L;
    for(size_t p=0;p<fixed.size();p++){
        auto [z,k]=fixed[p];int j=std::lower_bound(peaks.begin(),peaks.end(),z)-peaks.begin();
        T v=product(source,z);
        if(k==1){
            if(before[p]!=j+1)return false;
            if(j%2==0)lo=std::max(lo,v);else hi=std::min(hi,v);
        }else{
            // The moving root in branch j crosses this fixed position precisely at alpha=Q(z).
            if(before[p]!=j&&before[p]!=j+1)return false;
            bool root_before=before[p]==j+1;
            if(root_before==(j%2==0))lo=std::max(lo,v);else hi=std::min(hi,v);
        }
    }
    if(!(lo<hi))return false;
    const T x[]={.0694318442029737124L,.330009478207571868L,.669990521792428132L,.930568155797026288L};
    const T w[]={.1739274225687269287L,.3260725774312730713L,.3260725774312730713L,.1739274225687269287L};
    for(int iter=0;iter<62;iter++){
        T alpha=(lo+hi)/2;if(alpha==lo||alpha==hi)break;auto markers=fixed;
        Roots r;
        for(int k=0;k<6;k++){
            T a=k?peaks[k-1]:-2,b=k==5?3:peaks[k];
            for(int it=0;it<62;it++){
                T m=(a+b)/2;if(m==a||m==b)break;
                if((product(source,m)>alpha)==(k%2==0))a=m;else b=m;
            }
            T z=(a+b)/2;r.push_back(z);markers.emplace_back(z,0);
        }
        std::sort(markers.begin(),markers.end());
        std::string actual;for(auto [z,k]:markers)actual+=char('0'+k);
        if(actual!=aim.tail)return false;
        std::array<T,20> integral{};
        for(int i=0;i<20;i++){
            T a=markers[i].first,d=markers[i+1].first-a,av=0;
            for(int h=0;h<4;h++)av+=w[h]*product(r,a+x[h]*d);
            integral[i]=av*d;
        }
        bool lower=false,upper=false;
        for(int a=0;a<20;a++){
            T sum=0;
            for(int b=a+1;b<21;b++){
                sum+=integral[b-1];if(aim.positive[a]==aim.positive[b])continue;
                if(aim.positive[b]&&sum<=0)upper=true;
                if(!aim.positive[b]&&sum>=0)lower=true;
            }
        }
        if(lower&&upper)return false;
        if(!lower&&!upper){
            out<<aim.word;for(T v:r)out<<" "<<std::llround((v-r[0])/(r[5]-r[0])*1000000000000.L);
            out<<std::endl;return true;
        }
        if(lower)lo=alpha;else hi=alpha;
    }
    return false;
}
#ifndef FIBER_TARGET_LIBRARY
int main(int argc,char** argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string word,near;int distance,attempts=0,hits=0;
    while(in>>word>>distance>>near){
        Roots r(7);for(auto& u:r)in>>u;
        if(distance==0)r.resize(6);else r=derivative(r);
        T a=r[0],h=r.back()-a;for(auto& u:r)u=(u-a)/h;
        if(seen.count(word))continue;
        if(one_fiber(Aim(word),r,out)){seen.insert(word);hits++;}
        attempts++;
    }
    std::cerr<<attempts<<" targeted affine fibers, "<<hits<<" proposals\n";
}

#endif
