#include <algorithm>
#include <array>
#include <deque>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
using Words=unordered_set<string>;
int par(int n){return n%2 ? -1:1;}
int obstruction(const string& first,int mask,int dir,const Words& known,const Words& available){
    string start=first;int slots=__builtin_popcount((unsigned)mask),moving=7-slots,rank=0;
    for(char& c:start)if(c=='0' && (mask&(1<<rank++)))c='F';
    deque<string> work{start};Words seen{start};
    while(!work.empty()){
        string s=work.front();work.pop_front();
        array<int,28> low{},high{},extreme{};array<int,7> count{};
        int fixed=0,moved=0;vector<string> options;
        auto swap_at=[&](int i,int j){string z=s;swap(z[i],z[j]);options.push_back(z);};
        for(int i=0;i<28;i++){
            int d=s[i]=='F'?0:s[i]-'0',free_speed=-dir*par(moving-1-moved);
            if(!d){
                if(s[i]!='F'){
                    low[i]=high[i]=free_speed;
                    if(moving<=2 || (moving==3 && moved==1))extreme[i]=free_speed;
                }
                if(i+2<28&&s[i+1]=='1'&&(s[i+2]=='0'||s[i+2]=='F')){
                    if(s[i]=='0' && s[i+2]=='0' && free_speed>0)return 0;
                    if((s[i]=='0' && s[i+2]=='F' && free_speed>0) ||
                       (s[i]=='F' && s[i+2]=='0' && free_speed<0))swap_at(i,i+2);
                }
                if(s[i]=='F')++fixed;else ++moved;
            }else if(d<=slots){
                int degree=slots-d,idx=count[d];
                int left=max({0,fixed-d,idx-moving+1}),right=min({degree,fixed,idx});
                if(left>right){low[i]=-1;high[i]=1;count[d]++;continue;}
                int above=0;for(int j=i+1;j<28;++j)above+=(s[j]=='0'+d+1);
                int signal=-dir*par(degree-left+above);
                if(left==right)low[i]=high[i]=signal;
                else {low[i]=-1;high[i]=1;}
                if(moving==1)low[i]=high[i]=-dir;
            }
            count[d]++;
        }
        // With only one moving zero, once it is extremal among all zeroes
        // and beyond all derivative marks, the path may continue to infinity.
        if(moving==1 && ((dir==1 && s.front()=='0')||(dir==-1 && s.back()=='0')))return 0;
        for(int i=0;i<27;++i){
            int d=s[i]=='F'?0:s[i]-'0',e=s[i+1]=='F'?0:s[i+1]-'0';
            if(abs(d-e)<2)continue;
            if(extreme[i]<0 || extreme[i+1]>0)continue;
            if(high[i]<low[i+1] || (high[i]==0&&low[i+1]==0))continue;
            swap_at(i,i+1);
        }
        for(const auto& z:options){
            string w=z;replace(w.begin(),w.end(),'F','0');
            if(known.count(w))return 0;
            if(available.count(w)&&seen.insert(z).second)work.push_back(z);
        }
    }
    return seen.size();
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);int n,m;cin>>n>>m;Words known,available;vector<string> targets;string w;
    for(int i=0;i<n;++i){cin>>w;known.insert(w);}
    for(int i=0;i<m;++i){cin>>w;targets.push_back(w);available.insert(w);reverse(w.begin(),w.end());available.insert(w);}
    if(argc>1){targets.clear();while(cin>>w)targets.push_back(w);}
    for(const string& s:targets){
        bool done=false;
        for(int k:{5,6,4,3,2,1})for(int mask=1;mask<127&&!done;++mask){
            if(__builtin_popcount((unsigned)mask)!=k)continue;
            for(int g:{1,-1}){
                if(k==5 && g<0)continue;
                int n=obstruction(s,mask,g,known,available);
                if(n){cout<<s<<" "<<mask<<" "<<g<<" "<<n<<'\n';done=true;break;}
            }
        }
    }
}
