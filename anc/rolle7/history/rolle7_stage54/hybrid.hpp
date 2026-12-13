#include <stdexcept>
using Cell54=std::array<int32_t,420>;
std::vector<Cell54> cells54;
void loadCover54(const char* root){
    std::ifstream in(std::string(root)+".cells",std::ios::binary);if(!in)throw std::runtime_error("no partial cover");
    Cell54 c;
    while(in.read(reinterpret_cast<char*>(c.data()),sizeof(c)))cells54.push_back(c);
    if(!in.eof()||in.gcount()!=0)throw std::runtime_error("bad partial cover");
}
struct Query54 {std::array<long long,210> low,high;std::array<int,210> order;};
template<class B> Query54 makeQuery54(const B& low,const B& high,const std::string& tail){
    Query54 q;std::array<int,210> rank{};int n=0;
    for(int i=0;i<21;i++)for(int j=i+1;j<21;j++){
        q.low[n]=65536LL*std::max(0,low[j]-high[i]);q.high[n]=65536LL*(high[j]-low[i]);
        rank[n]=(i==0&&j==20)?0:(tail[i]=='1'&&tail[j]=='1')?1:(i==0||j==20)?2:(tail[i]=='0'&&tail[j]=='0')?3:4;
        q.order[n]=n;n++;
    }
    std::stable_sort(q.order.begin(),q.order.end(),[&](int a,int b){return rank[a]<rank[b];});return q;
}
bool covered54(const Query54& q){
    for(const auto& c:cells54){
        long long la=0,lb=1,ua=65536,ub=1;bool ok=true;
        for(int k:q.order){
            int l=c[2*k],h=c[2*k+1];
            if(q.low[k]*lb>la*h){la=q.low[k];lb=h;}
            if(l&&q.high[k]*ub<ua*l){ua=q.high[k];ub=l;}
            if(la*ub>ua*lb){ok=false;break;}
        }
        if(ok)return true;
    }
    return false;
}
