#define FIBER_TARGET_LIBRARY
#include "fiber_target49.cpp"
bool sweep_quadratic(const Aim& aim,const Roots& source,std::ostream& out){
    Roots s=derivative(source),peaks=derivative(s),layer=peaks;
    std::vector<Mark> fixed;
    for(int k=1;k<=4;k++){
        for(T z:layer)fixed.emplace_back(z,k);
        if(k<4)layer=derivative(layer);
    }
    std::sort(fixed.begin(),fixed.end());std::string expect,observed;
    std::vector<int> before;int zeros=0;
    for(char c:aim.tail)if(c=='1')zeros++;else if(c>'1'){expect+=char(c-1);before.push_back(zeros);}
    for(auto [z,k]:fixed)observed+=char('0'+k);
    if(observed!=expect)return false;
    T lo=-1e30L,hi=1e30L;
    for(size_t p=0;p<fixed.size();p++){
        auto [z,k]=fixed[p];int j=std::lower_bound(peaks.begin(),peaks.end(),z)-peaks.begin();
        T value=product(s,z);bool decreasing=(j%2!=0);
        if(k==1){
            if(before[p]!=j+1)return false;
            if(decreasing)lo=std::max(lo,value);else hi=std::min(hi,value);
        }else{
            if(before[p]!=j&&before[p]!=j+1)return false;
            bool root_before=before[p]==j+1;
            if(root_before==decreasing)lo=std::max(lo,value);else hi=std::min(hi,value);
        }
    }
    if(!(lo<hi))return false;
    for(T mix:{.5L,.25L,.75L,.1L,.9L,.03L,.97L,.003L,.997L,.375L,.625L}){
        T delta=lo+mix*(hi-lo);Roots moved;
        for(int k=0;k<5;k++){
            T a=k?peaks[k-1]:-4,b=k==4?5:peaks[k];
            for(int j=0;j<57;j++){
                T m=(a+b)/2;
                if((product(s,m)>delta)==(k%2==1))a=m;else b=m;
            }
            moved.push_back((a+b)/2);
        }
        auto primitive=[&](T t){return product(source,t)-6*delta*t;};
        T bottom=-1e30L,top=1e30L;
        for(int k=0;k<5;k++){
            T value=primitive(moved[k]);
            if(k%2==0)bottom=std::max(bottom,value);else top=std::min(top,value);
        }
        if(!(bottom<top))continue;
        T level=(bottom+top)/2;Roots critical;
        for(int k=0;k<6;k++){
            T a=k?moved[k-1]:-8,b=k==5?9:moved[k];
            for(int j=0;j<60;j++){
                T m=(a+b)/2;
                if((primitive(m)>level)==(k%2==0))a=m;else b=m;
            }
            critical.push_back((a+b)/2);
        }
        T intercept=critical[0],scale=critical.back()-intercept;
        for(auto& u:critical)u=(u-intercept)/scale;
        if(one_fiber(aim,critical,out))return true;
    }
    return false;
}
int main(int argc,char** argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string word,near;int distance,attempts=0,hits=0;
    while(in>>word>>distance>>near){
        Roots r(7);for(auto& u:r)in>>u;
        if(distance==0)r.resize(6);else r=derivative(r);
        T a=r[0],h=r.back()-a;for(auto& u:r)u=(u-a)/h;
        if(seen.count(word))continue;
        if(sweep_quadratic(Aim(word),r,out)){seen.insert(word);hits++;}
        attempts++;
    }
    std::cerr<<attempts<<" targeted quadratic fibers, "<<hits<<" proposals\n";
}
