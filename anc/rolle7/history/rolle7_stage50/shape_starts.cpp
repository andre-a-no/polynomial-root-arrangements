#define FIBER_TARGET_LIBRARY
#include "fiber_target49.cpp"
#include <random>
struct Pattern{
    std::string firstword;unsigned q,p;
    std::vector<std::pair<std::string,bool>> words;
    std::vector<int> above,below;
    bool possible=false;
};
int slot(int a,int b){return a*15+b;}
int main(int argc,char**argv){
    std::ifstream in(argv[1]);std::map<std::string,std::map<std::pair<unsigned,unsigned>,Pattern>> groups;
    std::string word,t;unsigned q,p;int rev;
    while(in>>word>>t>>q>>p>>rev){
        auto& m=groups[t][{q,p}];m.words.push_back({word,rev});if(m.firstword.empty()){
            m.firstword=word;m.q=q;m.p=p;
            for(int i=0;i<15;i++){
                ((q>>i)&1?m.above:m.below).push_back(slot(i,i));
                for(int j=i+1;j<15;j++)if(((p>>i)^(p>>j))&1)
                    ((p>>j)&1?m.above:m.below).push_back(slot(i,j));
            }
        }
    }
    std::ofstream out(argv[2]),hits(argv[3]);out.precision(17);std::set<std::string> positive;
    std::mt19937_64 g(505341);std::uniform_real_distribution<double> uni(0,1);
    auto attempt=[&](Roots s,bool search){
        Roots layer=s;std::vector<Mark> fixed;
        for(int k=0;k<=4;k++){
            for(auto z:layer)fixed.emplace_back(z,k);
            if(k<4)layer=derivative(layer);
        }
        std::sort(fixed.begin(),fixed.end());std::string tail;
        for(auto [z,k]:fixed)tail+=char('0'+k);
        auto it=groups.find(tail);if(it==groups.end())return;
        // Numerical only. Integrate first the polynomial S, then its first primitive.
        Roots c{1};for(T r:s){Roots next(c.size()+1);for(size_t k=0;k<c.size();k++){next[k]-=r*c[k];next[k+1]+=c[k];}c=next;}
        auto prim=[&](T x){T v=0;for(int k=5;k>=0;k--)v=v*x+c[k]/(k+1);return v*x;};
        auto second=[&](T x){T v=0;for(int k=5;k>=0;k--)v=v*x+c[k]/((k+1)*(k+2));return v*x*x;};
        std::array<T,225> slope{};std::array<T,15> val;
        for(int i=0;i<15;i++){T x=fixed[i].first;val[i]=second(x);slope[slot(i,i)]=prim(x);}
        for(int a=0;a<15;a++)for(int b=a+1;b<15;b++)slope[slot(a,b)]=(val[b]-val[a])/(fixed[b].first-fixed[a].first);
        for(auto& [key,m]:it->second){
            if(m.possible&&!search)continue;
            T lo=-1e30L,hi=1e30L;for(int z:m.above)hi=std::min(hi,slope[z]);for(int z:m.below)lo=std::max(lo,slope[z]);
            if(!(lo<hi))continue;
            if(!m.possible){
                for(auto [w,flip]:m.words){out<<w;for(int k=0;k<5;k++)out<<" "<<(double)(flip?1-s[4-k]:s[k]);out<<"\n";}
            }
            m.possible=true;
            if(!search)continue;
            T alpha=(lo+hi)/2;Roots r;
            for(int k=0;k<6;k++){
                T a=k?s[k-1]:-4,b=k==5?5:s[k];
                for(int j=0;j<53;j++){T m=(a+b)/2;if((prim(m)>alpha)==(k%2==0))a=m;else b=m;}
                r.push_back((a+b)/2);
            }
            T z=r[0],range=r.back()-z;for(T& x:r)x=(x-z)/range;
            for(auto [w,flipped]:m.words)if(!positive.count(w)){
                Roots orig=r;
                if(flipped){std::reverse(orig.begin(),orig.end());for(T& x:orig)x=1-x;}
                if(one_fiber(Aim(w),orig,hits))positive.insert(w);
            }
        }
    };
    int total=std::stoi(argv[4]),construct=std::stoi(argv[5]);std::ifstream seeds(argv[6]);std::string line;
    while(std::getline(seeds,line)){std::istringstream ss(line);Roots arr;T x;while(ss>>x)arr.push_back(x);if(arr.size()==7)arr=derivative(arr);arr=derivative(arr);if(arr.size()!=5)continue;T a=arr[0],h=arr.back()-a;for(T&v:arr)v=(v-a)/h;attempt(arr,false);}
    for(int i=0;i<total;i++){
        Roots s{0};T rate=i%4==0?1:i%4==1?3:i%4==2?7:13;
        for(int j=0;j<4;j++)s.push_back(s.back()+std::exp(-rate*uni(g)));
        for(auto& v:s)v/=s.back();
        attempt(s,i<construct);
    }
    int unique=0,local=0;for(auto& [tail,gs]:groups)for(auto& [key,m]:gs){
        unique++;local+=!m.possible;
        
    }
    std::cerr<<unique<<" partial patterns, "<<local<<" without samples, "<<positive.size()<<" proposed witnesses\n";
}
