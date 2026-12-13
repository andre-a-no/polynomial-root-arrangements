#include <stdexcept>
#include <cstdlib>
using All=std::array<int,28>;
using Term=std::pair<int,long long>;
std::vector<std::vector<Term>> conditions;
std::string arrangement;
void loadFull(const char* root){
    std::ifstream f(std::string(root)+".x");int count=0;f>>arrangement>>count;
    if(count<=0||arrangement.size()!=28)throw std::runtime_error("invalid layout");
    for(int r=0;r<count;r++){
        int n;f>>n;if(n<1||n>28)throw std::runtime_error("invalid sparsity");
        std::vector<Term> row;long long size=0,total=0;int last=-1;
        for(int j=0;j<n;j++){
            int index;long long a;f>>index>>a;
            if(index<=last||index>=28||a==0||std::abs(a)>1000000000LL)throw std::runtime_error("unsupported coefficient");
            row.push_back({index,a});size+=std::abs(a);total+=a;last=index;
        }
        if(!f||total!=0||size>10000000000LL)throw std::runtime_error("invalid homogeneous row");conditions.push_back(row);
    }
}
template<class Range> bool narrow(Range& lower,Range& upper,All& a,All& b){
    int used=0;
    for(int j=0;j<28;j++){
        bool marker=arrangement[j]!='0';
        a[j]=marker?lower[used]:-65536/4;
        b[j]=marker?upper[used]:65536*5/4;
        used+=marker;
    }
    if(used!=21)throw std::runtime_error("marker count");
    for(int pass=0;pass<4;pass++){
        for(int j=0;j<28;j++){
            if(j)a[j]=std::max(a[j],a[j-1]);
            if(j)b[27-j]=std::min(b[27-j],b[28-j]);
        }
        for(int j=0;j<28;j++)if(a[j]>b[j]||(j+1<28&&a[j]>=b[j+1]))return false;
        int touched=0;
        for(const auto& row:conditions){
            long long sup=0;
            for(const auto& [j,c]:row)sup+=std::max(c*a[j],c*b[j]);
            if(sup<0)return false;
            for(const auto& [j,c]:row){
                long long debt=(b[j]-a[j])*std::abs(c)-sup;
                if(debt<=0)continue;
                int delta=int(debt/std::abs(c));touched|=delta;
                if(c>0)a[j]+=delta;else b[j]-=delta;
            }
        }
        if(!touched)break;
    }
    used=0;for(int j=0;j<28;j++){
        if(a[j]>b[j]||(j+1<28&&a[j]>=b[j+1]))return false;
        if(arrangement[j]!='0'){lower[used]=a[j];upper[used++]=b[j];}
    }
    return true;
}
bool levelImpossible(const std::array<int,6>& lower,const std::array<int,6>& upper,const All& left,const All& right){
    using Z=__int128_t;
    std::vector<std::pair<int,int>> tests;
    All sgn{};
    for(int j=0;j<28;j++)if(arrangement[j]!='0'){
        int parity=std::count(arrangement.begin()+j,arrangement.end(),'0')%2;sgn[j]=1-2*parity;
    }
    for(int i=0;i<28;i++)for(int j=0;j<28;j++)if(i!=j&&(sgn[i]==0||sgn[j]==0)&&sgn[i]>=0&&sgn[j]<=0)tests.emplace_back(i,j);
    for(int mask=15;mask>=0;mask--){
        std::array<int,6> r=upper;
        for(int j=1;j<=4;j++)if(mask&(1<<(j-1)))r[j]=lower[j];
        std::array<Z,6> coeff{};
        for(int subset=0;subset<32;subset++){
            int degree=5;Z product=1;
            for(int j=1;j<=5;j++)if(subset&(1<<(j-1))){degree--;product*=-r[j];}
            coeff[degree]+=(420/(degree+2))*product;
        }
        auto primitive=[&](int x){
            Z result=0;
            for(int k=5;k>=0;k--)result=result*x+coeff[k];
            return result*x*x;
        };
        std::array<Z,6> critical;for(int j=0;j<6;j++)critical[j]=primitive(r[j]);
        std::array<Z,28> hi,lo;
        for(int i=0;i<28;i++){
            Z a=primitive(left[i]),b=primitive(right[i]);hi[i]=std::max(a,b);lo[i]=std::min(a,b);
            for(int j=0;j<6;j++)if(r[j]>=left[i]&&r[j]<=right[i]){
                if(hi[i]<critical[j])hi[i]=critical[j];if(lo[i]>critical[j])lo[i]=critical[j];
            }
        }
        tests.erase(std::remove_if(tests.begin(),tests.end(),[&](const auto& test){
            auto [i,j]=test;return hi[i]>lo[j]||(hi[i]==lo[j]&&sgn[i]==sgn[j]);
        }),tests.end());
        if(tests.empty())return false;
    }
    return true;
}
