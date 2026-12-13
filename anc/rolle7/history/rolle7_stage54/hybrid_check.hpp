#include <stdexcept>
std::vector<std::array<int32_t,420>> possibleShapes;
void loadCover54(const char* root){
    std::ifstream f(std::string(root)+".cells",std::ios::binary);
    if(!f)throw std::runtime_error("no admissible-region data");
    for(;;){
        std::array<int32_t,420> x;
        f.read(reinterpret_cast<char*>(x.data()),sizeof(x));
        if(!f){if(!f.eof()||f.gcount())throw std::runtime_error("short shape record");break;}
        for(int k=0;k<210;k++)if(x[2*k]<0||x[2*k+1]<=0||x[2*k]>x[2*k+1]||x[2*k+1]>131072)throw std::runtime_error("invalid gap");
        possibleShapes.emplace_back(x);
    }
}
template<class Range> bool survives54(const Range& lo,const Range& hi){
    std::array<long long,210> small,big;int n=0;
    for(int i=0;i<21;i++)for(int j=i+1;j<21;j++){
        small[n]=65536LL*std::max(0,lo[j]-hi[i]);big[n++]=65536LL*(hi[j]-lo[i]);
    }
    for(const auto& c:possibleShapes){
        long long A=0,B=1,C=65536,D=1;bool valid=true;
        for(int k=209;k>=0;k--){
            long long a=small[k],b=c[2*k+1],d=c[2*k],z=big[k];
            if(a*B>A*b){A=a;B=b;}
            if(d>0&&z*D<C*d){C=z;D=d;}
            if(A*D>B*C){valid=false;break;}
        }
        if(valid)return true;
    }
    return false;
}
