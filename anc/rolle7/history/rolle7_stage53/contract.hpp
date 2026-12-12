#include <stdexcept>
#include <limits>
struct WeightedMarker {int i;long long a;};
std::vector<std::vector<WeightedMarker>> inequalities;
std::string fullWord;
void loadFull(const char* root){
    std::ifstream in(std::string(root)+".x");int n;
    if(!(in>>fullWord>>n)||fullWord.size()!=28||n<1)throw std::runtime_error("missing full-word rows");
    while(n--){
        int m;in>>m;std::vector<WeightedMarker> v(m);
        for(auto& u:v)in>>u.i>>u.a;
        if(!in)throw std::runtime_error("incomplete row");inequalities.push_back(v);
    }
}
using All=std::array<int,28>;
template<class R> bool narrow(R& low,R& high,All& L,All& H){
    int slot=0;
    for(int i=0;i<28;i++)if(fullWord[i]=='0'){L[i]=-16384;H[i]=81920;}
        else{L[i]=low[slot];H[i]=high[slot++];}
    for(int run=0;run<4;run++){
        for(int i=1;i<28;i++)L[i]=std::max(L[i],L[i-1]);
        for(int i=26;i>=0;i--)H[i]=std::min(H[i],H[i+1]);
        for(int i=0;i<28;i++)if(L[i]>H[i]||(i&&L[i-1]>=H[i]))return false;
        bool change=false;
        for(const auto& row:inequalities){
            long long top=0;for(auto u:row)top+=u.a*(u.a>0?H[u.i]:L[u.i]);
            if(top<0)return false;
            for(auto u:row){
                long long a=std::abs(u.a),w=H[u.i]-L[u.i];
                if(top>=a*w)continue;
                int span=int((top+a-1)/a);
                if(u.a>0){int b=H[u.i]-span;change|=b>L[u.i];L[u.i]=std::max(L[u.i],b);}
                else{int b=L[u.i]+span;change|=b<H[u.i];H[u.i]=std::min(H[u.i],b);}
            }
        }
        if(!change)break;
    }
    for(int i=0;i<28;i++)if(L[i]>H[i]||(i&&L[i-1]>=H[i]))return false;
    slot=0;for(int i=0;i<28;i++)if(fullWord[i]!='0'){low[slot]=L[i];high[slot++]=H[i];}
    return true;
}
template<class Num> bool levelImpossible(const std::array<int,6>& l,const std::array<int,6>& h,const All& left,const All& right){
    std::array<unsigned,28> pairs{};std::array<int,28> signs{};int s=1;
    for(int i=27;i>=0;i--){if(fullWord[i]=='0')s=-s;else signs[i]=s;}
    for(int a=0;a<28;a++)for(int b=0;b<28;b++){
        if(a!=b&&(signs[a]==0||signs[b]==0)&&signs[a]>=0&&signs[b]<=0)pairs[a]|=1u<<b;
    }
    for(int v=0;v<16;v++){
        std::array<int,6> r=l;for(int j=0;j<4;j++)if(v&(1<<j))r[j+1]=h[j+1];
        std::array<Num,7> c{};c[0]=1;
        for(int j=0;j<6;j++){for(int k=j+1;k>0;k--)c[k]=c[k-1]-r[j]*c[k];c[0]*=-r[j];}
        for(int j=0;j<7;j++)c[j]*=420/(j+1);
        auto eval=[&](int t)->Num{Num z=c[6];for(int j=5;j>=1;j--)z=z*t+c[j];return z*t*t;};
        std::array<Num,6> at;for(int j=0;j<6;j++)at[j]=eval(r[j]);
        std::array<Num,28> lower,upper;
        for(int i=0;i<28;i++){
            Num p=eval(left[i]),q=eval(right[i]);lower[i]=std::min(p,q);upper[i]=std::max(p,q);
            for(int j=0;j<6;j++)if(left[i]<r[j]&&r[j]<right[i]){lower[i]=std::min(lower[i],at[j]);upper[i]=std::max(upper[i],at[j]);}
        }
        unsigned any=0;
        for(int a=0;a<28;a++){unsigned mask=pairs[a];while(mask){int b=__builtin_ctz(mask);mask&=mask-1;
                if(upper[a]>lower[b]||(upper[a]==lower[b]&&!signs[a]&&!signs[b]))pairs[a]&=~(1u<<b);}
            any|=pairs[a];}
        if(!any)return false;
    }
    return true;
}
