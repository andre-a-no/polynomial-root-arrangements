// Verify the small-cluster region without any search-engine code.
// Arguments: PLAN DEPTH OUTPUT independent. Every unresolved leaf retains its word.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using Exact=__int128_t;
constexpr int S=SIZELOC,dim=S-2,M=S*(S+1)/2;
using Grid=std::array<int,dim>;
struct Span {int lo,hi;};
using Layers=std::array<std::array<Span,S>,S>;
constexpr int unit=S==5?4096:2048;
int firstRoot,separation;
void ensure(bool condition){if(!condition)throw std::runtime_error("invalid interval or certificate");}
struct EndPolynomial {
    int degree;
    std::array<std::array<Exact,7>,7> derivative{};
    std::map<int,std::array<std::pair<int,int>,S>> ranks;
    EndPolynomial(Grid inner,bool finite){
        std::vector<int> roots;
        int left=finite?0:firstRoot, right=finite?6-S-firstRoot:0;
        roots.insert(roots.end(),left,unit*(1-separation)); roots.push_back(0);
        roots.insert(roots.end(),inner.begin(),inner.end());roots.push_back(unit);
        roots.insert(roots.end(),right,unit*separation);degree=roots.size();
        auto &c=derivative[0];c[0]=1;
        for(int i=0;i<degree;i++){
            std::array<Exact,7> next{};
            for(int j=0;j<=i;j++){next[j]-=roots[i]*c[j];next[j+1]+=c[j];}
            c=next;
        }
        for(int d=1;d<=degree;d++)
            for(int k=0;k<=degree-d;k++)derivative[d][k]=(k+1)*derivative[d-1][k+1];
    }
    std::pair<int,int> count_at(int x,int d){
        auto it=ranks.find(x);
        if(it==ranks.end()){
            std::array<int,7> signs{};
            for(int j=0;j<=degree;j++){
                Exact v=0;
                for(int k=degree-j;k>=0;k--)v=v*x+derivative[j][k];
                signs[j]=(v>0)-(v<0);
            }
            std::array<std::pair<int,int>,S> all{};
            for(int j=0;j<S;j++){
                int prev=0,changes=0,zeroMultiplicity=0;
                for(int k=j;k<=degree;k++){
                    if(!signs[k]){if(!prev)zeroMultiplicity++;continue;}
                    if(prev && prev!=signs[k])changes++;
                    prev=signs[k];
                }
                int le=degree-j-changes;
                all[j]={le-zeroMultiplicity,le};
            }
            it=ranks.emplace(x,all).first;
        }
        return it->second[d];
    }
    Span enclose(int d,int index){
        int left=0,right=unit;
        while(left<right){
            int mid=left+(right-left)/2;
            if(count_at(mid,d).second>index)right=mid;
            else left=mid+1;
        }
        auto [lt,le]=count_at(left,d);ensure(le>index);
        return (lt<=index)?Span{left,left}:Span{left-1,left};
    }
};
std::map<std::pair<Grid,bool>,Layers> cache;
Layers layers(Grid p,bool finite){
    auto key=std::make_pair(p,finite);auto it=cache.find(key);if(it!=cache.end())return it->second;
    EndPolynomial poly(p,finite);Layers v{};
    for(int d=0;d<S;d++)for(int k=0;k<S-d;k++)v[d][k]=poly.enclose(d,k+(finite?0:firstRoot));
    if(cache.size()>16000)cache.clear();
    cache[key]=v;return v;
}
struct Record {std::string word;unsigned signs;};
struct Proof {
    std::string pattern;std::vector<Record> words;std::vector<bool> uncovered;int depth;
    long long boxes=0;
    Proof(std::string t,std::vector<Record> records,int n):
        pattern(t),words(std::move(records)),uncovered(words.size()),depth(n){}
    void box(Grid lower,Grid upper,int level,const std::vector<int>& records){
        if(std::all_of(records.begin(),records.end(),[&](int i){return uncovered[i];}))return;
        boxes++;
        auto floor=layers(lower,true),ceiling=layers(upper,false);
        std::array<Span,M> marker;std::array<int,S> occurrence{};std::vector<int> critical;
        for(int j=0;j<M;j++){
            int d=pattern[j]-'0',k=occurrence.at(d)++;ensure(k<S-d);
            if(!d)critical.push_back(j);
            marker[j]={floor[d][k].lo,ceiling[d][k].hi};
        }
        for(int j=1;j<M;j++)marker[j].lo=std::max(marker[j].lo,marker[j-1].lo);
        for(int j=M-2;j>=0;j--)marker[j].hi=std::min(marker[j].hi,marker[j+1].hi);
        for(int j=0;j<M;j++)if(marker[j].lo>marker[j].hi||(j&&marker[j-1].lo>=marker[j].hi))return;
        std::map<std::pair<int,int>,std::pair<Exact,Exact>> areas;
        auto segment=[&](int a,int b){
            auto key=std::make_pair(a,b);auto it=areas.find(key);if(it!=areas.end())return it->second;
            auto distance=[&](int j,int c,bool left)->Span{
                if(j==c)return {0,0};
                Span x=left?marker[c]:marker[j],y=left?marker[j]:marker[c];
                return {std::max(0,y.lo-x.hi),y.hi-x.lo};
            };
            constexpr int weights[]={41,216,27,272,27,216,41};
            Exact minimum=0,maximum=0;
            for(int n=0;n<=6;n++){
                Exact low=1,high=1;
                for(int ext=0;ext<6-S;ext++){
                    int m=ext<firstRoot ? 6*(separation-1)*unit+(6-n)*marker[a].lo+n*marker[b].lo
                                      :6*separation*unit-(6-n)*marker[a].hi-n*marker[b].hi;
                    low*=m;high*=6*separation*unit;
                }
                for(int c:critical){
                    ensure(c<=a||c>=b);
                    Span x=distance(a,c,c<=a),y=distance(b,c,c<=a);
                    low*=(6-n)*x.lo+n*y.lo;high*=(6-n)*x.hi+n*y.hi;
                }
                minimum+=weights[n]*low;maximum+=weights[n]*high;
            }
            minimum*=std::max(0,marker[b].lo-marker[a].hi);
            maximum*=marker[b].hi-marker[a].lo;
            // Keep the universal positive quadrature denominator throughout.
            int factorsToRight=6-S-firstRoot+int(std::count_if(critical.begin(),critical.end(),[&](int c){return c>=b;}));
            if(factorsToRight%2){std::swap(minimum,maximum);minimum=-minimum;maximum=-maximum;}
            ensure(minimum<=maximum);return areas.emplace(key,std::make_pair(minimum,maximum)).first->second;
        };
        std::array<unsigned,M> noRise{},noFall{},tested{};
        std::vector<int> live;
        for(int id:records){
            if(uncovered[id])continue;
            unsigned signs=words[id].signs;bool possible=true;
            for(int a=0;a<M-1&&possible;a++){
                bool positive=(signs>>a)&1;unsigned right=positive?~signs:signs;
                right&=((1u<<M)-1)&~((1u<<(a+1))-1);
                if(right&(positive?noFall[a]:noRise[a])){possible=false;break;}
                for(unsigned bits=right&~tested[a];bits;bits&=bits-1){
                    int b=__builtin_ctz(bits),left=a;unsigned bit=1u<<b;tested[a]|=bit;
                    Exact lo=0,hi=0;
                    for(int stop:critical)if(a<stop&&stop<b){
                        auto v=segment(left,stop);lo+=v.first;hi+=v.second;left=stop;
                    }
                    auto v=segment(left,b);lo+=v.first;hi+=v.second;
                    if(hi<=0)noRise[a]|=bit;
                    if(lo>=0)noFall[a]|=bit;
                    if((positive?noFall[a]:noRise[a])&bit){possible=false;break;}
                }
            }
            if(possible)live.push_back(id);
        }
        if(live.empty())return;
        Grid widths{};for(int j=0;j<dim;j++)widths[j]=upper[j]-lower[j];
        int axis=std::max_element(widths.begin(),widths.end())-widths.begin();
        if(level==depth||widths[axis]<=1){for(int i:live)uncovered[i]=true;return;}
        Grid left=upper,right=lower;int mid=lower[axis]+widths[axis]/2;
        for(int j=0;j<=axis;j++)left[j]=std::min(left[j],mid);
        for(int j=axis;j<dim;j++)right[j]=std::max(right[j],mid);
        box(right,upper,level+1,live);box(lower,left,level+1,live);
    }
};
int main(int argc,char** argv){
    ensure(argc==8);firstRoot=std::stoi(argv[6]);separation=std::stoi(argv[7]);ensure(firstRoot>=0&&firstRoot<=6-S&&separation>=2&&separation<=32);std::ifstream input(argv[1]);std::ofstream output(argv[3]);
    ensure(input.good()&&output.good());std::string t,w;unsigned mask;
    std::map<std::string,std::vector<Record>> groups;
    while(input>>t>>w>>mask){ensure(t.size()==M&&mask<(1u<<M));groups[t].push_back({w,mask});}
    for(auto &entry:groups){
        Proof proof(entry.first,std::move(entry.second),std::stoi(argv[2]));
        std::vector<int> ids(proof.words.size());std::iota(ids.begin(),ids.end(),0);
        Grid lower{},upper;upper.fill(unit);proof.box(lower,upper,0,ids);
        for(int i:ids)if(!proof.uncovered[i])output<<proof.words[i].word<<"\n";
    }
}
