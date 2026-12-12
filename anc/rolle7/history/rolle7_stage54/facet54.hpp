struct Face54 {std::vector<std::pair<int,int>> terms;long long bound;};
std::vector<Face54> faces54;
std::string seedPath54;int deepest54=-1;
std::array<int,42> seed54{};
void readFaces(const char* root){
    seedPath54=std::string(root)+".seed";std::ifstream in(std::string(root)+".faces");int n;
    while(in>>n){Face54 f;in>>f.bound;for(int k=0;k<n;k++){int i,d;in>>i>>d;f.terms.emplace_back(i,d);}faces54.push_back(f);}
}
template<class R> bool clipFaces(R& l,R& h){
    for(int repeat=0;repeat<2;repeat++)for(const auto& f:faces54){
        long long v=-f.bound;for(auto [i,d]:f.terms)v+=1LL*d*(d>0?h[i]:l[i]);
        if(v<0)return false;
        for(auto [i,d]:f.terms){auto k=std::abs(d);int width=h[i]-l[i];
            if(v<1LL*k*width){int w=int((v+k-1)/k);if(d>0)l[i]=h[i]-w;else h[i]=l[i]+w;}
        }
    }
    return true;
}
