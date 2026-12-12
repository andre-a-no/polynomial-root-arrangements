#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
struct W{
 string s;unsigned char cnt[29][7]{},pos[7][8]{};
 explicit W(string v):s(v){for(int i=0;i<(int)s.size();i++){int c=s[i]-'0';copy(cnt[i],cnt[i]+7,cnt[i+1]);pos[c][cnt[i][c]]=i;cnt[i+1][c]++;}}
};
struct Routes{int mask=0;vector<pair<int,int>> steps;};
vector<W>P,Q;unordered_map<string,int> pi,qi;int known;vector<unsigned char>active;
bool fits(const W&w,int r,const W&q){
 int j=0;int x=w.pos[0][r];
 for(int i=0;i<28;i++){int c=w.s[i]-'0',k=w.cnt[i][c],high=21,l=j;
  auto cnt=[&](int a,int n){int total=6-a;if(n<0||n>total){high=-1;return;}
   if(n)l=max(l,q.pos[a][n-1]+1);if(n<total)high=min(high,(int)q.pos[a][n]);};
  int z=w.cnt[i][0]-(x<i);cnt(0,z);
  if(c){cnt(c,k);cnt(c-1,k+(i<x));}else if(i!=x){l=max(l,(int)q.pos[0][z]);high=min(high,(int)q.pos[0][z]);}
  if(l>high)return false;
  if(i==x){while(l<=high){bool ok=true;for(int a=0;a<6;a++)if((q.cnt[l][a]^w.cnt[i][a+1])&1){ok=false;break;}if(ok)break;++l;}if(l>high)return false;}
  j=l+(!c&&i!=x);
 }
 return true;
}
vector<array<Routes,2>> qroute;unordered_map<int,Routes> proute;
Routes build(int pw,int rank,int dir,bool quotient){
 const W&w=quotient?Q[pw]:P[pw];const int n=quotient?6:7,sg=dir?1:-1,r=quotient?-1:w.pos[0][rank];
 Routes ans;string s=w.s;
 for(int i=0;i<(int)s.size();++i){
  int c=s[i]-'0';if(c>(quotient?0:1))continue;
  if(!c&&i+2<(int)s.size()&&s[i+1]=='1'&&s[i+2]=='0'){
   const int a=w.cnt[i][0];
   if(!quotient&&(i==r||i+2==r)){
    int k=(i==r?rank:rank-1),v=-sg*(((5-k)&1)?-1:1);
    if((i==r&&v<0)||(i+2==r&&v>0))ans.steps.emplace_back(pw,rank+(i==r?1:-1));
   }else{
    int k=a-(!quotient&&i>r);
    if(-sg*(((5-k)&1)?-1:1)>0)ans.mask|=1<<k;
   }
  }
  if(i==r)continue;
  int vel;
  if(!c){int k=w.cnt[i][0]-(!quotient&&i>r);vel=-sg*(((5-k)&1)?-1:1);}
  else vel=-sg*(((5-w.cnt[i][2])&1)?-1:1);
  int j=i+vel;if(j<0||j>=(int)s.size()||s[j]-'0'<c+2)continue;
  swap(s[i],s[j]);auto &lookup=quotient?qi:pi;auto it=lookup.find(s);if(it!=lookup.end())ans.steps.emplace_back(it->second,rank);swap(s[i],s[j]);
 }return ans;
}
vector<vector<int>> initialQ;unordered_map<uint64_t,unsigned char> memo;
bool path(int p,int r,int q,int dir){
 if(!active[p])return false;
 uint64_t key=(((uint64_t)p*7+r)*Q.size()+q)*2+dir;
 auto it=memo.find(key);if(it!=memo.end()){assert(it->second!=2);return it->second;}
 if(!fits(P[p],r,Q[q])){if(p>=known)memo[key]=0;return false;}
 if(p<known)return true;
 int id=(p*7+r)*2+dir;
 if(!proute.count(id))proute.emplace(id,build(p,r,dir,false));
 const auto&pr=proute.at(id);const auto&qr=qroute[q][dir];bool ok=(pr.mask&qr.mask)!=0;memo[key]=2;
 if(!ok)for(auto [pp,rr]:pr.steps)if(path(pp,rr,q,dir)){ok=true;break;}
 if(!ok)for(auto [qq,_]:qr.steps)if(path(p,r,qq,dir)){ok=true;break;}
 memo[key]=ok;return ok;
}
int main(int argc,char**argv){
 ifstream a(argv[1]),b(argv[2]),c(argv[3]);ofstream out(argv[4]);string s;
 while(a>>s){pi[s]=P.size();P.emplace_back(s);}known=P.size();
 while(b>>s){assert(!pi.count(s));pi[s]=P.size();P.emplace_back(s);}
 while(c>>s){qi[s]=Q.size();Q.emplace_back(s);}
 active.assign(P.size(),1);qroute.resize(Q.size());for(int j=0;j<(int)Q.size();j++)for(int d=0;d<2;d++)qroute[j][d]=build(j,0,d,true);
 int u=P.size()-known;initialQ.resize(u*7);
 for(int i=known;i<(int)P.size();++i) if(P[i].s<string(P[i].s.rbegin(),P[i].s.rend())){
  for(int r=0;r<7;r++){auto&v=initialQ[(i-known)*7+r];for(int q=0;q<(int)Q.size();q++)if(fits(P[i],r,Q[q]))v.push_back(q);}
 }
 for(int pass=0;;pass++){
  memo.clear();vector<int>bad;
  for(int i=known;i<(int)P.size();i++){
   if(!active[i]||P[i].s>string(P[i].s.rbegin(),P[i].s.rend()))continue;
   array<int,7> ri={0,1,2,3,4,5,6};sort(ri.begin(),ri.end(),[&](int x,int y){return initialQ[(i-known)*7+x].size()<initialQ[(i-known)*7+y].size();});
   for(int r:ri){
    bool ok=false;for(int q:initialQ[(i-known)*7+r])if(path(i,r,q,0)&&path(i,r,q,1)){ok=true;break;}
    if(!ok){bad.push_back(i);out<<P[i].s<<" "<<r<<" "<<pass<<"\n";break;}
   }
  }
  out.flush();if(bad.empty())break;for(int i:bad){active[i]=0;active[pi.at(string(P[i].s.rbegin(),P[i].s.rend()))]=0;}
 }
}
