std::vector<std::pair<std::array<int,21>,long long>> facetList;
void readFaces(const char* root){
    std::ifstream in(std::string(root)+".faces");if(!in)throw std::runtime_error("missing planes");int n;
    while(in>>n){
        std::array<int,21> coeff{};long long z;in>>z;int last=-1;
        if(n<1||n>21||std::abs(z)>1000000000LL)throw std::runtime_error("invalid plane");
        for(int k=0;k<n;k++){
            int i,c;in>>i>>c;if(i<=last||i>=21||std::abs(c)>1024||c==0)throw std::runtime_error("invalid coefficients");
            coeff[i]=c;last=i;
        }
        facetList.emplace_back(coeff,z);
    }
}
template<class V> bool clipFaces(V& lower,V& upper){
    for(int r=0;r<2;r++)for(const auto& [coeff,b]:facetList){
        long long maximum=0;
        for(int j=0;j<21;j++)maximum+=std::max(1LL*coeff[j]*lower[j],1LL*coeff[j]*upper[j]);
        if(maximum<b)return false;
        for(int j=0;j<21;j++)if(coeff[j]){
            int k=std::abs(coeff[j]);long long need=1LL*k*(upper[j]-lower[j])-(maximum-b);
            if(need>0){int move=int(need/k);if(coeff[j]>0)lower[j]+=move;else upper[j]-=move;}
        }
    }
    return true;
}
