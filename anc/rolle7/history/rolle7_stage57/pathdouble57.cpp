#include <algorithm>
#include <array>
#include <deque>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
using Words=unordered_set<string>;
int par(int n){return n%2?-1:1;}
int obstruction(string s,int p,int q,int sign,const Words& known,const Words& allowed){
    deque<string> work{s};Words seen{s};
    while(!work.empty()){
        s=work.front();work.pop_front();
        array<int,8> right{};array<int,30> low{},high{};
        int a=s.find('X'),b=s.find('Y'),k=p+q;
        for(int i=29;i>=0;i--){
            if(s[i]>='X')continue;
            int d=s[i]-'0';
            if(d<=k){
                int f=i<a?par(k-d):(i>b?1:par(max(q-d,0)));
                int v=-sign*f*par(right[d+1]);
                if(i>a && i<b && k-d>max(p-d,0)+max(q-d,0)){low[i]=-1;high[i]=1;}
                else low[i]=high[i]=v;
                if(d==0 && s.compare(i,3,"010")==0 && sign*f*par(right[2])>0)return 0;
            }
            right[d]++;
        }
        for(int i=0;i<29;i++){
            int u=s[i]-'0',v=s[i+1]-'0';
            if(s[i]>='X' && s[i+1]>='X')continue;
            if(s[i]>='X' || s[i+1]>='X'){
                char c=max(s[i],s[i+1]);if(min(u,v)<(c=='X'?p:q))continue;
            }else if(abs(u-v)<2)continue;
            if(high[i]<low[i+1] || (high[i]==0 && low[i+1]==0))continue;
            string z=s;swap(z[i],z[i+1]);string w=z;w.erase(w.find('Y'),1);w.erase(w.find('X'),1);
            if(known.count(w))return 0;
            if(allowed.count(w)&&seen.insert(z).second)work.push_back(z);
        }
    }
    return seen.size();
}
int main(int argc,char**argv){ios::sync_with_stdio(false);int n,m;cin>>n>>m;Words known,available;vector<string> pending;string s;
    for(int i=0;i<n;i++){cin>>s;known.insert(s);}
    for(int i=0;i<m;i++){cin>>s;pending.push_back(s);available.insert(s);reverse(s.begin(),s.end());available.insert(s);}
    if(argc>1){pending.clear();while(cin>>s)pending.push_back(s);}
    for(const string&w:pending){
        bool done=false;
        for(auto [p,q]:vector<pair<int,int>>{{1,1},{1,2},{2,1},{2,2},{1,3},{3,1},{2,3},{3,2},{3,3},{1,6},{6,1},{2,5},{5,2},{3,4},{4,3},{1,4},{4,1},{1,5},{5,1},{2,4},{4,2}}){
            for(int i=0;i<=28&&!done;i++)for(int j=i;j<=28&&!done;j++)for(int g:{-1,1}){
                if(p+q==7 && g<0)continue;
                string s=w;s.insert(j,"Y");s.insert(i,"X");
                int n=obstruction(s,p,q,g,known,available);
                if(n){cout<<w<<" "<<p<<" "<<q<<" "<<i<<" "<<j<<" "<<g<<" "<<n<<'\n';done=true;break;}
            }
            if(done)break;
        }
    }
}
