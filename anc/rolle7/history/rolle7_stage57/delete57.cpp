#include <algorithm>
#include <array>
#include <fstream>
#include <string>
#include <vector>
using namespace std;
struct W{
 string s;int cnt[29][7]={},pos[7][8]={};
 W(string w):s(w){for(int i=0;i<(int)s.size();++i){int d=s[i]-'0';copy(cnt[i],cnt[i]+7,cnt[i+1]);pos[d][cnt[i][d]]=i;++cnt[i+1][d];}}
};
bool fits(const W& w,int r,const W& q){
 int j=0;
 for(int i=0;i<28;++i){
  int d=w.s[i]-'0',k=w.cnt[i][d];int low=j,high=21;
  auto require_count=[&](int a,int n){int total=6-a;if(n<0||n>total){high=-1;return;}
   if(n)low=max(low,q.pos[a][n-1]+1);if(n<total)high=min(high,q.pos[a][n]);};
  int z=w.cnt[i][0]-(r<i);
  require_count(0,z);
  if(d){require_count(d,k);require_count(d-1,k+(i<r));}
  else if(i!=r){low=max(low,q.pos[0][z]);high=min(high,q.pos[0][z]);}
  if(low>high)return false;
  if(i==r){
    while(low<=high){
     bool good=true;
     for(int a=0;a<6;++a)
       if(((6-a-q.cnt[low][a])&1)!=((6-a-w.cnt[i][a+1])&1)){good=false;break;}
     if(good)break;++low;
    }if(low>high)return false;
  }
  j=low+(!d&&i!=r);
 }
 return true;
}
int main(int argc,char**argv){
 ifstream files(argv[1]),words(argv[2]);ofstream o(argv[3]);vector<W> qs;string s;
 while(files>>s)qs.emplace_back(s);
 while(words>>s){W w(s);int best=100000;
   o<<s;
   for(int r=0;r<7;++r){int cnt=0;for(auto& q:qs)cnt+=fits(w,w.pos[0][r],q);o<<" "<<cnt;best=min(best,cnt);}
   o<<"\n";
 }
}
