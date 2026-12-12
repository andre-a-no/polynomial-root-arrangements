#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
using Points=array<unsigned char,7>;
int parity(int n){return (n&1)?-1:1;}
struct Word {
    string s;array<int,28> d{},den{},curve{},zeros{},ordinal{};int prefix[29][7]{},loc[7][7]{};vector<int> possible,terminal;array<int,27> neighbor{};
    explicit Word(string v):s(v){array<int,8> right{};neighbor.fill(-1);
        for(int i=0;i<28;i++){int d=s[i]-'0';copy(prefix[i],prefix[i]+7,prefix[i+1]);ordinal[i]=prefix[i][d];loc[d][ordinal[i]]=i;prefix[i+1][d]++;}
        for(int i=27;i>=0;i--){d[i]=s[i]-'0';den[i]=parity(right[d[i]+1]);curve[i]=parity(right[2]);zeros[i]=right[0];right[d[i]]++;
            if(s.compare(i,3,"010")==0)terminal.push_back(i);}
    }
};
vector<Word> words;int knownCount=0;unordered_map<string,int> id;
struct Direction{
    int m=0,k=0,sg=1;vector<int> p;bool blocks=false,drop=false;bool locked[7][7]{};
    Direction()=default;
    int lower[8][7]{},upper[8][7]{},acrossLow[7][7]{},acrossHigh[7][7]{};
    Direction(vector<int> ex,int sign):m(ex.size()),sg(sign),p(ex){
        for(int v:p)k+=v;assert(1<=k&&k<=7&&m>=1&&m<=7);
        int left=0;
        for(int j=0;j<=m;j++){
            for(int d=0;d<=min(6,k);d++){
                int deg=k-d,L=0,R=0;
                for(int h=0;h<m;h++)(h<j?L:R)+=max(0,p[h]-d);
                int lo=max(L,left-d),hi=min(left,deg-R);
                if(j<m)locked[j][d]=d<p[j];
                if(lo==hi)lower[j][d]=upper[j][d]=-sg*parity(deg-lo);
                else {lower[j][d]=-1;upper[j][d]=1;}
                if(j<m && d>=p[j]){
                    lo=max(0,left-(d-p[j]));hi=min(deg,left);
                    if(lo==hi)acrossLow[j][d]=acrossHigh[j][d]=-sg*parity(deg-lo);
                    else {acrossLow[j][d]=-1;acrossHigh[j][d]=1;}
                }
            }
            if(j<m)left+=p[j];
        }
    }
    bool finite(const Word&w,const Points& a) const {
        if(blocks)return true;
        if(k==7 && sg<0)return false;
        int far=7-k;
        if(far>=3 || (far==2&&sg>0))return true;
        array<int,8> counts{},expected{};
        for(int j=0;j<28;j++)if(w.d[j]==0)counts[upper_bound(a.begin(),a.begin()+m,j)-a.begin()]++;
        if(far==2){expected[0]++;expected[m]++;}
        if(far==1)expected[sg>0?0:m]++;
        int right=k;
        for(int j=0;j<m;j++){
            right-=p[j];int Psign=a[j]==28?1:parity(w.zeros[a[j]]+(w.d[a[j]]==0));
            int target=-Psign*sg*parity(right);
            if(p[j]>=3 || (p[j]==2 && target<0))return true;
            if(p[j]==2){expected[j]++;expected[j+1]++;}
            else expected[target>0?j+1:j]++;
        }
        return counts!=expected;
    }
};
uint64_t key(int w,const Points&a,int m){uint64_t k=w;for(int j=0;j<m;j++)k=(k<<5)|a[j];return k;}
enum {escape=-1,exhausted=-2};
int explore(int start,const Direction&R,const Points&initial,int cap){
    const bool bounded=R.finite(words[start],initial);
    const bool drop=R.drop || (!R.blocks && R.k==7 && R.sg<0);
    vector<pair<int,Points>> queue{{start,initial}};unordered_set<uint64_t> seen{key(start,initial,R.m)};
    for(size_t h=0;h<queue.size();h++){
        auto [n,a]=queue[h];auto&w=words[n];array<int,29> layer{};int j=0;
        for(int i=0;i<29;i++){while(j<R.m&&a[j]<=i)++j;layer[i]=j;}
        if(drop){
            if((w.s.compare(0,7,"0123456")==0 && a[0]>=7)||(w.s.compare(21,7,"6543210")==0 && a[R.m-1]<=21))return escape;
        }else if(!bounded){
            bool limit=true;
            const int far=7-R.k;
            if(far==2 || (far==1&&R.sg>0))for(int d=0;d<=R.k;d++)if(w.d[d]!=d)limit=false;
            if(far==2 || (far==1&&R.sg<0))for(int d=0;d<=R.k;d++)if(w.d[27-d]!=d)limit=false;
            int right=R.k,last=-1;const auto&initialWord=words[start];
            for(int t=0;t<R.m&&limit;t++){
                right-=R.p[t];int i=a[t],pre=initial[t];
                int ps=pre==28?1:parity(initialWord.zeros[pre]+(initialWord.d[pre]==0));
                if(R.p[t]==1){
                    int j=i+(-ps*R.sg*parity(right)>0?0:-1);
                    if(j<=last||j<0||j>=28||w.d[j]!=0)limit=false;
                    last=j;
                }else{
                    int l=i>=2 && w.d[i-1]==1?i-2:i-1;
                    if(l<=last||l<0||l+2>=28||w.s.compare(l,3,"010")||!(i==l+1||i==l+2))limit=false;
                    last=l+2;
                }
            }
            if(limit)return escape;
        }
        for(int i:w.terminal)if(layer[i]==layer[i+2] && max(-R.lower[layer[i]][0]*w.curve[i],-R.upper[layer[i]][0]*w.curve[i])>0)return escape;
        auto enqueue=[&](int w,const Points&b){if(seen.insert(key(w,b,R.m)).second)queue.emplace_back(w,b);};
        for(int i:w.possible){
            int slot=layer[i];if(slot!=layer[i+1])continue;
            int d=w.d[i],e=w.d[i+1];
            int hi=w.den[i]>0?R.upper[slot][d]:-R.lower[slot][d];
            int lo=w.den[i+1]>0?R.lower[slot][e]:-R.upper[slot][e];
            if(hi<lo || (hi==0&&lo==0))continue;
            if(d>R.k || e>R.k){
                int fixed=d>R.k?i:i+1,moving=d>R.k?i+1:i;
                int original=words[start].loc[w.d[fixed]][w.ordinal[fixed]];
                if(w.prefix[fixed][w.d[moving]]!=words[start].prefix[original][w.d[moving]])continue;
                int initialSign=parity(7-w.d[moving]-words[start].prefix[original][w.d[moving]]);
                if(initialSign<R.lower[slot][w.d[moving]]||initialSign>R.upper[slot][w.d[moving]])continue;
            }
            int v=w.neighbor[i];if(v<knownCount)return escape;enqueue(v,a);
        }
        for(int r=0;r<R.m;r++)for(int move:{-1,1}){
            int i=a[r]-(move<0);
            if(i<0||i>=28||(move<0&&r&&a[r]==a[r-1])||(move>0&&r+1<R.m&&a[r]==a[r+1]))continue;
            int d=w.d[i];if(R.locked[r][d]||d>R.k)continue;
            if(w.prefix[a[r]][d]!=words[start].prefix[initial[r]][d])continue;
            int initialSign=parity(7-d-words[start].prefix[initial[r]][d]);
            if(initialSign<R.acrossLow[r][d]||initialSign>R.acrossHigh[r][d])continue;
            int lo=R.acrossLow[r][d]*w.den[i],hi=R.acrossHigh[r][d]*w.den[i];
            if(move<0?max(lo,hi)<=0:min(lo,hi)>=0)continue;
            Points b=a;b[r]+=move;enqueue(n,b);
        }
        if((int)seen.size()>cap)return exhausted;
    }
    return seen.size();
}
void load(istream&stream,vector<int>&targets){
    int n,m;stream>>n>>m;knownCount=n;string s;
    auto put=[&](string v){id[v]=words.size();words.emplace_back(v);};
    for(int i=0;i<n;++i){stream>>s;put(s);}
    for(int i=0;i<m;++i){stream>>s;targets.push_back(words.size());put(s);reverse(s.begin(),s.end());put(s);}
    for(int i=n;i<(int)words.size();i++){
        auto&w=words[i];string v=w.s;
        for(int j=0;j<27;j++)if(abs(w.d[j]-w.d[j+1])>=2){
            swap(v[j],v[j+1]);auto it=id.find(v);
            if(it!=id.end()){w.neighbor[j]=it->second;w.possible.push_back(j);}
            swap(v[j],v[j+1]);
        }
        stable_sort(w.possible.begin(),w.possible.end(),[&](int a,int b){return w.neighbor[a]<w.neighbor[b];});
    }
}
#ifndef MULTI_NO_MAIN
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int>targets;load(cin,targets);
    ifstream f(argv[1]);string pattern;vector<Direction> directions;
    while(f>>pattern){vector<int>p;for(char c:pattern)p.push_back(c-'0');directions.emplace_back(p,1);if(directions.back().k!=7)directions.emplace_back(p,-1);}
    int trials=stoi(argv[2]),offset=stoi(argv[3]),stride=stoi(argv[4]),cap=stoi(argv[5]);bool control=argc>6;
    if(control){string s;targets.clear();while(cin>>s)targets.push_back(id.at(s));}
    for(int u=offset;u<(int)targets.size();u+=stride){
        int w=targets[u];mt19937 gen(580831u+w-knownCount);bool done=false;
        for(int step=0;step<trials&&!done;step++){
            const Direction&R=directions[gen()%directions.size()];Points a{};
            vector<int> special;for(int j:words[w].terminal){special.push_back(j+1);special.push_back(j+2);}
            for(int j:words[w].possible)if(words[w].neighbor[j]<knownCount)special.push_back(j+1);
            for(int j=0;j<R.m;j++)a[j]=(!special.empty()&&gen()%3)?special[gen()%special.size()] : gen()%29;
            sort(a.begin(),a.begin()+R.m);
            int n=explore(w,R,a,cap);
            if(n>0){cout<<words[w].s<<" ";for(int p:R.p)cout<<p;cout<<" "<<R.sg<<" "<<n;for(int j=0;j<R.m;j++)cout<<" "<<(int)a[j];cout<<endl;done=true;}
        }
    }
}
#endif
