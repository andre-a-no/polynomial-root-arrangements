// Standalone verifier. No search-engine headers or routines are used.
// Input: tail canonical_word positive_mask, grouped internally by tail.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

std::vector<std::array<long long,5>> extraShape;
void readShape(const char* root){
    std::ifstream fi(std::string(root)+".s");std::array<long long,5> row;
    while(fi>>row[0]>>row[1]>>row[2]>>row[3]>>row[4])extraShape.push_back(row);
}
template<class Range> bool shapeReject(const std::string& tail,const Range& low,const Range& high){
    for(const auto& coeff:extraShape){
        long long negated=0;int k=0;
        for(int i=0;i<21;i++)if(tail[i]=='1'){
            long long z=-coeff[k++];
            negated+=std::min(z*(long long)low[i],z*(long long)high[i]);
        }
        if(k!=5)throw std::runtime_error("second derivative marker count");
        if(negated>0)return true;
    }
    return false;
}
using Exact=__int128_t;
constexpr int scale=65536, count=21;
using Point=std::array<int,4>;
using Bound=std::pair<int,int>;
using Ranges=std::array<Bound,count>;
struct Integral{Exact min,max;};
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
constexpr int choose(int n,int k){return k==0||k==n?1:choose(n-1,k-1)+choose(n-1,k);}
constexpr int offset(int d){return 21-(7-d)*(6-d)/2;}
std::map<Point,Ranges> cache;

Ranges enclose(Point p){
    auto old=cache.find(p);if(old!=cache.end())return old->second;
    std::array<int,6> r={0,p[0],p[1],p[2],p[3],scale};
    std::array<Exact,7> c{};c[0]=1;
    for(int i=0;i<6;i++){
        std::array<Exact,7> next{};
        for(int j=0;j<=i;j++){next[j]-=c[j]*r[i];next[j+1]+=c[j];}
        c=next;
    }
    // Monomial coefficients of the six derivatives, divided by d!.
    std::array<std::array<Exact,7>,7> derivative{};
    for(int d=0;d<=6;d++)for(int j=d;j<=6;j++)derivative[d][j-d]=c[j]*choose(j,d);
    std::unordered_map<int,std::array<int8_t,7>> known;
    auto rank=[&](int x,int d){
        auto it=known.find(x);
        if(it==known.end()){
            std::array<int8_t,7> signs{};
            for(int j=0;j<=6;j++){
                Exact v=0;for(int e=6-j;e>=0;e--)v=v*x+derivative[j][e];
                signs[j]=(v>0)-(v<0);
            }
            it=known.emplace(x,signs).first;
        }
        int variation=0,last=0,zeros=0;
        for(int j=d;j<=6;j++){int s=it->second[j];
            if(s==0){if(last==0)zeros++;}
            else{if(last*s<0)variation++;last=s;}
        }
        return Bound{6-d-variation-zeros,6-d-variation};
    };
    Ranges result;
    for(int j=0;j<6;j++)result[j]={r[j],r[j]};
    for(int d=1;d<=5;d++)for(int k=0;k<6-d;k++){
        int a=result[offset(d-1)+k].first,b=result[offset(d-1)+k+1].second;
        while(b-a>1){
            int m=a+(b-a)/2;auto [less,atmost]=rank(m,d);
            if(less>k)b=m;
            else if(atmost<=k)a=m;
            else{a=b=m;break;}
        }
        for(int x:{a,b}){auto [l,h]=rank(x,d);if(l<=k && k<h){a=b=x;break;}}
        result[offset(d)+k]={a,b};
    }
    if(cache.size()>60000)cache.clear();
    cache.emplace(p,result);return result;
}
using Three=std::array<int,3>;
using ReducedRanges=std::array<Bound,15>;
constexpr int reducedOffset(int d){return 15-(6-d)*(5-d)/2;}
std::map<Three,ReducedRanges> reducedCache;

ReducedRanges reducedBounds(Three p){
    auto old=reducedCache.find(p);if(old!=reducedCache.end())return old->second;
    std::array<int,5> r={0,p[0],p[1],p[2],scale};
    std::array<Exact,6> c{};c[0]=1;
    for(int i=0;i<5;i++){
        std::array<Exact,6> next{};
        for(int j=0;j<=i;j++){next[j]-=c[j]*r[i];next[j+1]+=c[j];}
        c=next;
    }
    // Monomial coefficients of the six derivatives, divided by d!.
    std::array<std::array<Exact,6>,6> derivative{};
    for(int d=0;d<=5;d++)for(int j=d;j<=5;j++)derivative[d][j-d]=c[j]*choose(j,d);
    std::unordered_map<int,std::array<int8_t,6>> known;
    auto rank=[&](int x,int d){
        auto it=known.find(x);
        if(it==known.end()){
            std::array<int8_t,6> signs{};
            for(int j=0;j<=5;j++){
                Exact v=0;for(int e=5-j;e>=0;e--)v=v*x+derivative[j][e];
                signs[j]=(v>0)-(v<0);
            }
            it=known.emplace(x,signs).first;
        }
        int variation=0,last=0,zeros=0;
        for(int j=d;j<=5;j++){int s=it->second[j];
            if(s==0){if(last==0)zeros++;}
            else{if(last*s<0)variation++;last=s;}
        }
        return Bound{5-d-variation-zeros,5-d-variation};
    };
    ReducedRanges result;
    for(int j=0;j<5;j++)result[j]={r[j],r[j]};
    for(int d=1;d<=4;d++)for(int k=0;k<5-d;k++){
        int a=result[reducedOffset(d-1)+k].first,b=result[reducedOffset(d-1)+k+1].second;
        while(b-a>1){
            int m=a+(b-a)/2;auto [less,atmost]=rank(m,d);
            if(less>k)b=m;
            else if(atmost<=k)a=m;
            else{a=b=m;break;}
        }
        for(int x:{a,b}){auto [l,h]=rank(x,d);if(l<=k && k<h){a=b=x;break;}}
        result[reducedOffset(d)+k]={a,b};
    }
    if(reducedCache.size()>40000)reducedCache.clear();
    reducedCache.emplace(p,result);return result;
}
struct Record {std::string word;uint32_t positive; std::array<int,9> clips{};};
std::pair<std::string,uint32_t> decode(const std::string&w){
    std::string t;uint32_t mask=0;int right=0;
    for(auto it=w.rbegin();it!=w.rend();++it){
        if(*it=='0')right++;
        else{t.push_back(char(*it-1));mask=(mask<<1)|(right%2==0);}
    }
    std::reverse(t.begin(),t.end());return {t,mask};
}
struct Inequality {std::array<int,4> a;int minimum;};
std::vector<Inequality> certified;
bool intersectCuts(Point& lower,Point& upper){
    for(int cycle=0;cycle<3;cycle++){
        auto previous=std::make_pair(lower,upper);
        for(const auto& cut:certified){
            std::array<int,4> maximum{};int total=0;
            for(int k=0;k<4;k++){
                maximum[k]=std::max(cut.a[k]*lower[k],cut.a[k]*upper[k]);
                total+=maximum[k];
            }
            if(total<cut.minimum)return false;
            for(int k=0;k<4;k++){
                int a=cut.a[k],req=cut.minimum-total+maximum[k];
                if(a>0){
                    int q=req/a;if(req%a<0)q--;
                    lower[k]=std::max(lower[k],q);
                }else if(a<0){
                    int q=req/a;if(req%a<0)q++;
                    upper[k]=std::min(upper[k],q);
                }
            }
        }
        for(int k=1;k<4;k++)lower[k]=std::max(lower[k],lower[k-1]);
        for(int k=2;k>=0;k--)upper[k]=std::min(upper[k],upper[k+1]);
        for(int k=0;k<4;k++)if(lower[k]>upper[k])return false;
        if(previous==std::make_pair(lower,upper))break;
    }
    return true;
}
std::pair<int,int> averageRange(int a,int b,const std::array<int,count>&low,
             const std::array<int,count>&high,const std::array<int,6>& critical){
    // For z between A and B, use the fraction (z-A)/(B-A).
    // If any outward vertex of the position box violates ordering, retain 0 or 1 as appropriate.
    auto endpoints=[&](int A,int z,int B){
        std::array<Bound,2> interval;
        int x=high[A],y=low[z],t=high[B];
        interval[0]=(t<=x||y<=x)?Bound{0,1}:Bound{std::min(y-x,t-x),t-x};
        x=low[A];y=high[z];t=low[B];
        interval[1]=(t<=x||y>=t)?Bound{1,1}:Bound{std::max(0,y-x),t-x};
        return interval;
    };
    std::array<std::array<Bound,2>,6> val;std::array<int,6> type;unsigned bits=0;int right=0;
    for(int i=0;i<6;i++){
        int c=critical[i];
        if(c==a||c==b){val[i]={Bound{1,1},Bound{1,1}};type[i]=c==a?0:2;}
        else if(c<a){
            // (b-a)/(b-c) is 1 minus the rank of a inside [c,b].
            auto q=endpoints(c,a,b);
            for(int k=0;k<2;k++)val[i][k]={q[1-k].second-q[1-k].first,q[1-k].second};
            type[i]=0;
        }else if(c>b){val[i]=endpoints(a,b,c);type[i]=2;}
        else{val[i]=endpoints(a,c,b);type[i]=1;}
        right+=(type[i]==2);
        if((long long)val[i][0].first*val[i][1].second!=(long long)val[i][1].first*val[i][0].second)bits|=1u<<i;
    }
    int lo=1,hi=-1;unsigned vertex=0;
    do{
        constexpr int weight[]={41,216,27,272,27,216,41};Exact sum=0;
        for(int j=0;j<=6;j++){
            Exact prod=1;
            for(int k=0;k<6;k++){
                auto [v,den]=val[k][(vertex>>k)&1];
                int eval=type[k]==0?6*den-(6-j)*v:type[k]==1?j*den-6*v:6*den-j*v;
                prod*=eval;
            }
            sum+=weight[j]*prod;
        }
        int s=((sum>0)-(sum<0))*(right%2?-1:1);lo=std::min(lo,s);hi=std::max(hi,s);
        if(lo<0&&hi>0)break;
        vertex=(vertex-bits)&bits;
    }while(vertex);
    return {lo,hi};
}
struct Checker{
    std::string tail;
    std::vector<Record> words;
    std::vector<bool> reached;
    std::array<int,count> label;
    std::array<int,6> critical;
    int maxdepth;
    long long boxes=0;
    Checker(std::string t,std::vector<Record> w,int depth):tail(t),words(std::move(w)),reached(words.size()),maxdepth(depth){
        std::array<int,6> k{};
        for(int i=0;i<count;i++){
            int d=t[i]-'0';check(d>=0&&d<=5&&k[d]<6-d,"invalid multiplicity");
            if(d==0)critical[k[0]]=i;
            label[i]=offset(d)+k[d]++;
        }
        for(int d=0;d<=5;d++)check(k[d]==6-d,"tail");
    }
    // Bound the antiderivative at an independent point in each marker interval.
    // The four varying roots enter the integral separately and affinely.
    void check_vertices(const Point& lower,const Point& upper,
                        const std::array<int,count>& low,const std::array<int,count>& high,
                        std::vector<int>& survivors) const {
        using Mask=uint32_t;
        std::array<Mask,count> impossibleUp{},impossibleDown{};
        for(int id:survivors){
            Mask positive=words[id].positive;
            for(int a=0;a<count-1;a++)for(int b=a+1;b<count;b++){
                if(((positive>>a)^(positive>>b))&1u){
                    if((positive>>b)&1u)impossibleUp[a]|=1u<<b;
                    else impossibleDown[a]|=1u<<b;
                }
            }
        }
        for(unsigned v=0;v<16;v++){
            std::array<Exact,4> r;
            for(int j=0;j<4;j++)r[j]=(v&(1u<<j))?upper[j]:lower[j];
            Exact e1=r[0]+r[1]+r[2]+r[3];
            Exact e2=(r[0]+r[1])*(r[2]+r[3])+r[0]*r[1]+r[2]*r[3];
            Exact e3=r[0]*r[1]*(r[2]+r[3])+r[2]*r[3]*(r[0]+r[1]);
            Exact e4=r[0]*r[1]*r[2]*r[3];
            auto H=[&](int arg){
                Exact x=arg,x2=x*x,x3=x*x2,x4=x2*x2;
                return 60*x4*x3 - 70*(scale+e1)*x3*x3
                     + 84*(scale*e1+e2)*x3*x2 - 105*(scale*e2+e3)*x4
                     + 140*(scale*e3+e4)*x3 - 210*scale*e4*x2;
            };
            std::array<int,6> crit={0,int(r[0]),int(r[1]),int(r[2]),int(r[3]),scale};
            std::array<Exact,6> hc;for(int k=0;k<6;k++)hc[k]=H(crit[k]);
            std::array<Exact,count> aMin,aMax;
            for(int i=0;i<count;i++){
                Exact v0=H(low[i]),v1=H(high[i]);
                aMin[i]=std::min(v0,v1);aMax[i]=std::max(v0,v1);
                for(int k=0;k<6;k++)if(crit[k]>=low[i]&&crit[k]<=high[i]){
                    aMin[i]=std::min(aMin[i],hc[k]);aMax[i]=std::max(aMax[i],hc[k]);
                }
            }
            bool any=false;
            for(int a=0;a<count-1;a++){
                Mask candidates=impossibleUp[a]|impossibleDown[a];
                while(candidates){
                    int b=__builtin_ctz(candidates);Mask bit=1u<<b;candidates^=bit;
                    if(aMax[b]>aMin[a])impossibleUp[a]&=~bit;
                    if(aMin[b]<aMax[a])impossibleDown[a]&=~bit;
                }
                any|=bool(impossibleUp[a]|impossibleDown[a]);
            }
            if(!any)return;
        }
        survivors.erase(std::remove_if(survivors.begin(),survivors.end(),[&](int id){
            Mask m=words[id].positive;
            for(int a=0;a<count-1;a++){
                if((m>>a)&1u){if(impossibleDown[a]&~m)return true;}
                else if(impossibleUp[a]&m)return true;
            }
            return false;
        }),survivors.end());
    }

    void visit(Point lower,Point upper,const std::vector<int>& ids,int level){
        if(std::none_of(ids.begin(),ids.end(),[&](int i){return !reached[i];}))return;
        boxes++;
        if(level%3==0 && !intersectCuts(lower,upper))return;
        if(level%3==0 && level<=24){
            for(int repeat=0;repeat<2;repeat++){
                Point nextLo=lower,nextHi=upper;
                for(int index=0;index<4;index++){
                    Three lo{},hi{};int k=0;
                    for(int i=0;i<4;i++)if(i!=index){lo[k]=lower[i];hi[k++]=upper[i];}
                    auto lowRoots=reducedBounds(lo),highRoots=reducedBounds(hi);
                    int pos=critical[index+1];std::array<int,6> num{};
                    for(int j=0;j<count;j++){
                        int d=tail[j]-'0',n=num[d]++;
                        if(d<2)continue;
                        int slot=reducedOffset(d-1)+n;
                        if(j<pos)nextLo[index]=std::max(nextLo[index],lowRoots[slot].first);
                        if(j>pos)nextHi[index]=std::min(nextHi[index],highRoots[slot].second);
                    }
                }
                for(int i=1;i<4;i++)nextLo[i]=std::max(nextLo[i],nextLo[i-1]);
                for(int i=2;i>=0;i--)nextHi[i]=std::min(nextHi[i],nextHi[i+1]);
                for(int i=0;i<4;i++)if(nextLo[i]>nextHi[i])return;
                if(nextLo==lower && nextHi==upper)break;
                lower=nextLo;upper=nextHi;
            }
        }
        std::array<int,6> x={0,lower[0],lower[1],lower[2],lower[3],scale};
        std::array<int,6> y={0,upper[0],upper[1],upper[2],upper[3],scale};
        for(int i=0;i<5;i++)if(x[i]>=y[i+1])return;
        Ranges left=enclose(lower),right=enclose(upper);
        std::array<int,count> low{},high{};
        int lo=0,hi=scale;
        for(int i=0;i<count;i++){lo=std::max(lo,left[label[i]].first);low[i]=lo;}
        for(int i=count;i-->0;){hi=std::min(hi,right[label[i]].second);high[i]=hi;}
        for(int i=0;i<count;i++)if(low[i]>high[i]||(i+1<count&&low[i]>=high[i+1]))return;
        if(shapeReject(tail,low,high))return;
        std::array<Ranges,6> diff;
        for(int k=0;k<6;k++){
            int c=critical[k];Ranges least=left,most=right;
            if(k>0&&k<5&&level%3==0){
                Point a=lower,b=upper;
                for(int j=0;j<4;j++){
                    if(j>=k-1)a[j]=std::max(lower[j],upper[k-1]);
                    if(j<=k-1)b[j]=std::min(upper[j],lower[k-1]);
                }
                least=enclose(a);most=enclose(b);
            }
            for(int j=0;j<count;j++){
                int a=low[j]-high[c],b=high[j]-low[c];
                if(k>0&&k<5&&level%3==0){
                    a=std::max(a,least[label[j]].first-y[k]);
                    b=std::min(b,most[label[j]].second-x[k]);
                }
                diff[k][j]=j==c?Bound{0,0}:Bound{a,b};
            }
            int floor=-scale,ceil=scale;
            for(int j=0;j<count;j++){floor=std::max(floor,diff[k][j].first);diff[k][j].first=floor;}
            for(int j=count;j-->0;){ceil=std::min(ceil,diff[k][j].second);diff[k][j].second=ceil;}
            for(int j=0;j<count;j++)if(diff[k][j].first>diff[k][j].second||(j+1<count&&diff[k][j].first>=diff[k][j+1].second))return;
        }
        std::array<std::array<Integral,count>,count> areas;
        std::array<uint32_t,count> computed{};
        auto area=[&](int a,int b){
            if(computed[a]&(1u<<b))return areas[a][b];
            int negative=0;
            int al[6],ar[6],bl[6],br[6];
            for(int k=0;k<6;k++){
                int c=critical[k];
                check(c<=a||c>=b,"unpartitioned integral");
                auto distance=[&](int j)->Bound{
                    if(j==c)return {0,0};
                    if(c<=a)return {std::max(0,diff[k][j].first),diff[k][j].second};
                    return {std::max(0,-diff[k][j].second),-diff[k][j].first};
                };
                auto aa=distance(a),bb=distance(b);
                al[k]=aa.first;ar[k]=aa.second;bl[k]=bb.first;br[k]=bb.second;
                check(0<=al[k]&&al[k]<=ar[k]&&0<=bl[k]&&bl[k]<=br[k],"bad offsets");
                if(c>=b)negative++;
            }
            Exact lowSum=0,highSum=0;
            constexpr int weights[7]={41,216,27,272,27,216,41};
            for(int j=0;j<=6;j++){
                Exact v=1,z=1;
                for(int k=0;k<6;k++){v*=6*al[k]+j*(bl[k]-al[k]);z*=6*ar[k]+j*(br[k]-ar[k]);}
                lowSum+=v*weights[j];highSum+=z*weights[j];
            }
            constexpr int factor=93312;
            check(lowSum%factor==0 && highSum%factor==0,"quadrature");
            int wlo=std::max(0,low[b]-high[a]),whi=high[b]-low[a];
            for(const auto& origin:diff){wlo=std::max(wlo,origin[b].first-origin[a].second);whi=std::min(whi,origin[b].second-origin[a].first);}
            Exact a0=lowSum/factor*wlo,a1=highSum/factor*whi;
            Integral v=negative%2?Integral{-a1,-a0}:Integral{a0,a1};
            computed[a]|=1u<<b;return areas[a][b]=v;
        };
        // Build implications independently for individual words (no masks of word sets).
        std::array<uint32_t,count> tested{},forbidUp{},forbidDown{};
        auto incompatible=[&](uint32_t mask){
            constexpr uint32_t all=(1u<<count)-1;
            for(int a=0;a<count-1;a++){
                bool positive=(mask>>a)&1;uint32_t later=(positive?~mask:mask)&all&~((1u<<(a+1))-1);
                if(later&(positive?forbidDown[a]:forbidUp[a]))return true;
                uint32_t fresh=later&~tested[a];
                while(fresh){
                    int b=__builtin_ctz(fresh);uint32_t bit=1u<<b;fresh^=bit;tested[a]|=bit;
                    Exact lowerSum=0,upperSum=0;int prev=a;
                    for(int j:critical)if(a<j&&j<b){
                        Integral v=area(prev,j);lowerSum+=v.min;upperSum+=v.max;prev=j;
                    }
                    // Search ignores all pairs on an individual monotone segment.
                    if(prev==a)continue;
                    Integral v=area(prev,b);lowerSum+=v.min;upperSum+=v.max;
                    if(upperSum<=0)forbidUp[a]|=bit;
                    if(lowerSum>=0)forbidDown[a]|=bit;
                    if(bit&(positive?forbidDown[a]:forbidUp[a]))return true;
                }
            }
            return false;
        };
        auto rejected_local=[&](const Record& word){
            int pos=0;
            for(int size=3;size<=5;size++)for(int first=0;first+size<=6;first++){
                int k=word.clips[pos++];if(!k)continue;
                int last=first+size-1;
                // The smallest neighbouring gap must be (k-1) times the cluster width.
                int bound=(k-1)*(y[last]-x[first]);
                if(first && x[first]-y[first-1]<bound)continue;
                if(last<5 && x[last+1]-y[last]<bound)continue;
                return true;
            }
            return false;
        };
        std::vector<int> survivors;
        for(int id:ids)if(!reached[id]&&!rejected_local(words[id])&&!incompatible(words[id].positive))survivors.push_back(id);
        if(level>=5 && level%4==1 && !survivors.empty()){
            std::map<std::pair<int,int>,std::pair<int,int>> saved;
            survivors.erase(std::remove_if(survivors.begin(),survivors.end(),[&](int id){
                uint32_t mask=words[id].positive;
                for(int a=0;a<count-1;a++)for(int b=a+1;b<count;b++){
                    if(!(((mask>>a)^(mask>>b))&1u))continue;
                    int mid=std::count_if(critical.begin(),critical.end(),[&](int x){return a<x&&x<b;});
                    if(mid<1||mid>2)continue;
                    auto key=std::make_pair(a,b);auto it=saved.find(key);
                    if(it==saved.end())it=saved.emplace(key,averageRange(a,b,low,high,critical)).first;
                    if(((mask>>b)&1u)?it->second.second<=0:it->second.first>=0)return true;
                }
                return false;
            }),survivors.end());
        }
        if(level>=8 && !survivors.empty())check_vertices(lower,upper,low,high,survivors);
        if(survivors.empty())return;
        std::array<int,4> widths{};
        for(int i=0;i<4;i++)widths[i]=upper[i]-lower[i];
        int axis=std::max_element(widths.begin(),widths.end())-widths.begin();
        if(level==maxdepth || widths[axis]<=1){for(int id:survivors)reached[id]=true;return;}
        int mid=(upper[axis]+lower[axis])/2;
        Point rlow=lower,lhigh=upper;rlow[axis]=mid;lhigh[axis]=mid;
        for(int i=1;i<4;i++)rlow[i]=std::max(rlow[i],rlow[i-1]);
        for(int i=2;i>=0;i--)lhigh[i]=std::min(lhigh[i],lhigh[i+1]);
        // The reverse traversal also tests order-independence of the ledger.
        visit(rlow,upper,survivors,level+1);visit(lower,lhigh,survivors,level+1);
    }
};

#ifndef REPLAY_WITHOUT_MAIN
int main(int argc,char**argv){
    check(argc==10,"replay PLAN DEPTH OUTPUT independent");int depth=std::stoi(argv[2]);check(depth>=0&&depth<=64,"depth");
    readShape(argv[9]);std::ifstream file(argv[9]);check(bool(file),"bounds");Inequality cut;
    while(file>>cut.a[0]>>cut.a[1]>>cut.a[2]>>cut.a[3]>>cut.minimum)certified.push_back(cut);
    std::ifstream in(argv[1]);std::ofstream out(argv[3]);check(in.good()&&out.good(),"IO");
    std::map<std::string,std::vector<Record>> groups;std::string t,w;uint32_t m;
    while(in>>t>>w>>m){
        check(w.size()==28&&t.size()==21,"bad input");
        std::string reverse=w;std::reverse(reverse.begin(),reverse.end());
        check(w<reverse,"canonical form");
        check((decode(w)==std::make_pair(t,m)||decode(reverse)==std::make_pair(t,m)),"signed tail binding");
        Record row{w,m};for(auto &k:row.clips){in>>k;check(bool(in),"rule list");}groups[t].push_back(row);
    }
    for(auto &g:groups){
        Checker c(g.first,std::move(g.second),depth);
        std::vector<int> ids;for(size_t i=0;i<c.words.size();i++)ids.push_back(i);
        int min4=std::stoi(argv[5]),max4=std::stoi(argv[6]),min1=std::stoi(argv[7]),max1=std::stoi(argv[8]);
        c.visit({min1,min1,min1,std::max(min4,min1)},{std::min(max1,max4),max4,max4,max4},ids,0);
        int n=0;for(size_t i=0;i<c.words.size();i++)if(!c.reached[i]){out<<c.words[i].word<<"\n";n++;}
        out.flush();std::cerr<<g.first<<" "<<ids.size()<<" "<<n<<" "<<c.boxes<<"\n";
    }
}

#endif
