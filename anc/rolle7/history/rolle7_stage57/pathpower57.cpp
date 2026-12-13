#include <algorithm>
#include <array>
#include <deque>
#include <iostream>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;

using Words=unordered_set<string>;
string original(string s){s.erase(s.find('X'),1);return s;}
int parity(int n){return n%2 ? -1:1;}

// A successful path is allowed to stop as soon as it reaches an old witness.
int obstruction(const string& start,int power,int sign,const Words& known,const Words& available){
    deque<string> work{start};
    Words seen{start};
    while(!work.empty()){
        string s=work.front();work.pop_front();
        array<int,8> right{};array<int,29> speed{};
        int a=s.find('X');
        for(int i=28;i>=0;i--){
            if(s[i]=='X')continue;
            int d=s[i]-'0',side=i<a?-1:1;
            if(d<=power){
                speed[i]=-sign*parity(right[d+1])*((power-d)%2?side:1);
                if(d==0 && s.compare(i,3,"010")==0 &&
                   sign*(power%2?side:1)*parity(right[2])>0)return 0;
            }
            right[d]++;
        }
        for(int i=0;i<28;i++){
            int u=s[i]=='X'?-1:s[i]-'0',v=s[i+1]=='X'?-1:s[i+1]-'0';
            if(u<0 || v<0){if(max(u,v)!=power)continue;}
            else if(abs(u-v)<2)continue;
            if(speed[i]<speed[i+1] || (speed[i]==0 && speed[i+1]==0))continue;
            string q=s;swap(q[i],q[i+1]);
            string w=original(q);
            if(known.count(w))return 0;
            if(available.count(w) && seen.insert(q).second)work.push_back(q);
        }
    }
    return seen.size();
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);int n,m;cin>>n>>m;Words known,available;vector<string> pending;
    string s;
    for(int i=0;i<n;i++){cin>>s;known.insert(s);}
    for(int i=0;i<m;i++){cin>>s;pending.push_back(s);available.insert(s);reverse(s.begin(),s.end());available.insert(s);}
    if(argc>1 && string(argv[1])=="check"){
        int k,i,g;while(cin>>s>>k>>i>>g)cout<<obstruction(s.substr(0,i)+"X"+s.substr(i),k,g,known,available)<<'\n';
        return 0;
    }
    if(argc>1){pending.clear();while(cin>>s)pending.push_back(s);}
    for(const string&w:pending){
        bool done=false;
        for(int k=1;k<=7&&!done;k++)for(int i=0;i<29&&!done;i++)for(int g:{-1,1}){
            if(k==7 && g<0)continue;
            int count=obstruction(w.substr(0,i)+"X"+w.substr(i),k,g,known,available);
            if(count){cout<<w<<" "<<k<<" "<<i<<" "<<g<<" "<<count<<'\n';done=true;break;}
        }
    }
}
