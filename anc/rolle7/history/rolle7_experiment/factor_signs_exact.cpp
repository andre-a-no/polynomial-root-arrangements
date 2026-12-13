// Exact, integer-only replay of factor_signs.py, plus sextic-type compatibility.
// No floating-point arithmetic or numerical optimization is used.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int N=7, POINTS=28, UNKNOWN=2;
struct Node {vector<int> S;int j,mask,m;};
struct Rel {int a,i,b,k;};
struct Product {int parent;vector<pair<int,int>> terms;};
struct Bound {int lo,hi;};
vector<vector<int>> subsets;
vector<Node> nodes;
map<pair<int,int>,int> index_node;
vector<Rel> relations;
vector<Product> products;
vector<int> sextics;
int mask_of(const vector<int>& S){int m=0;for(int x:S)m|=1<<x;return m;}
void combinations(int at,int left,vector<int>& S){
 if(!left){subsets.push_back(S);return;}
 for(int x=at;x<=N-left;x++){S.push_back(x);combinations(x+1,left-1,S);S.pop_back();}
}
void initialize(){
 vector<int> S;
 for(int k=1;k<=N;k++)combinations(0,k,S);
 for(auto& T:subsets){int mask=mask_of(T),k=T.size();
  if(k==6)sextics.push_back(mask);
  for(int j=0;j<=k;j++){index_node[{mask,j}]=nodes.size();nodes.push_back({T,j,mask,k-j});}
 }
 for(auto& U:subsets){int n=U.size(),um=mask_of(U);
  if(n>=2)for(int bits=1;bits<(1<<n);bits++){
   vector<int> S,T;for(int i=0;i<n;i++)((bits>>i&1)?S:T).push_back(U[i]);
   if(T.empty() || S>T)continue;
   int sm=mask_of(S),tm=mask_of(T);
   for(int j=1;j<n;j++){
    Product p{index_node.at({um,j}),{}};
    for(int a=0;a<=j;a++)if(a<=(int)S.size() && j-a<=(int)T.size())p.terms.push_back({index_node.at({sm,a}),index_node.at({tm,j-a})});
    products.push_back(p);
   }
  }
  for(int j=0;j<n;j++)for(int i=0;i<n-j-1;i++){int v=index_node.at({um,j});relations.push_back({v,i,v,i+1});}
  for(int j=0;j<n-1;j++)for(int i=0;i<n-j-1;i++){
   int a=index_node.at({um,j}),b=index_node.at({um,j+1});relations.push_back({a,i,b,i});relations.push_back({b,i,a,i+1});
  }
  if(n>=3)for(int r:U){int tm=um^(1<<r);
   for(int j=1;j<n-1;j++)for(int i=0;i<n-j-1;i++){
    int a=index_node.at({um,j}),b=index_node.at({tm,j});relations.push_back({a,i,b,i});relations.push_back({b,i,a,i+1});
   }
  }
 }
 for(auto& S:subsets){int sm=mask_of(S),n=S.size();
  for(int x:S){if(x==N-1 || (sm>>(x+1)&1))continue;int tm=(sm^(1<<x))|(1<<(x+1));
   for(int j=1;j<n;j++)for(int i=0;i<n-j;i++)relations.push_back({index_node.at({sm,j}),i,index_node.at({tm,j}),i});
  }
 }
}

struct WordTypes {
 int blocks,count;
 vector<vector<vector<uint64_t>>> masks;
 vector<uint64_t> all;
 WordTypes(const string& path){
  ifstream f(path);if(!f)throw runtime_error("Cannot open sextic word types");string w;vector<string> words;
  while(f>>w){if(w.size()!=21)throw runtime_error("Bad sextic word");words.push_back(w);}
  count=words.size();if(count!=2706)throw runtime_error("Expected 2706 sextic word types");blocks=(count+63)/64;
  all.assign(blocks,~uint64_t(0));if(count%64)all.back()=(uint64_t(1)<<(count%64))-1;
  masks.assign(21,vector<vector<uint64_t>>(21,vector<uint64_t>(blocks,0)));
  const int offset[6]={0,6,11,15,18,20};
  for(int k=0;k<count;k++){array<int,6> seen{};vector<int> order;
   for(char c:words[k]){int j=c-'0';if(j<0||j>=6)throw runtime_error("Bad digit");order.push_back(offset[j]+seen[j]++);}
   for(int j=0;j<6;j++)if(seen[j]!=6-j)throw runtime_error("Bad multiplicity");
   for(int i=0;i<21;i++)for(int j=i+1;j<21;j++)masks[order[i]][order[j]][k/64]|=uint64_t(1)<<(k%64);
  }
 }
 bool compatible(const vector<Bound>& B)const{
  if(B.size()!=21)throw runtime_error("Bad sextic bounds");
  vector<uint64_t> bits=all;
  for(int a=0;a<21;a++)for(int b=0;b<21;b++)if(a!=b&&B[a].hi<=B[b].lo){
   bool any=false;for(int k=0;k<blocks;k++){bits[k]&=masks[a][b][k];any|=bits[k]!=0;}if(!any)return false;
  }
  return true;
 }
};

struct Propagation {
 vector<array<int,POINTS>> signs;
 vector<vector<Bound>> bounds;
 int changes=0,rounds=0;bool conflict=false;
 Propagation(const string& w){
  if(w.size()!=POINTS)throw runtime_error("Bad septic word length");
  array<vector<int>,N> pos;
  for(int i=0;i<POINTS;i++){int j=w[i]-'0';if(j<0||j>=N)throw runtime_error("Bad digit");pos[j].push_back(i);}
  for(int j=0;j<N;j++)if(static_cast<int>(pos[j].size())!=N-j)throw runtime_error("Bad septic multiplicity");
  array<int,N> counts{};for(char c:w){counts[c-'0']++;for(int j=0;j<N-1;j++)if(counts[j]-counts[j+1]<0||counts[j]-counts[j+1]>1)throw runtime_error("Not a formal Rolle word");}
  signs.resize(nodes.size());bounds.resize(nodes.size());
  for(int v=0;v<(int)nodes.size();v++){
   auto& z=nodes[v];int n=z.S.size();signs[v].fill(UNKNOWN);
   if(z.j==n){signs[v].fill(1);continue;}
   if(z.j==0 || n==N){
    vector<int> points;
    if(z.j==0)for(int i:z.S)points.push_back(pos[0][i]);else points=pos[z.j];
    for(int p:points)bounds[v].push_back({p,p});
    for(int x=0;x<POINTS;x++){
     int right=0;bool zero=false;for(int p:points){right+=p>x;zero|=p==x;}
     signs[v][x]=zero?0:(right%2?-1:1);
    }
   }else for(int i=0;i<n-z.j;i++)bounds[v].push_back({pos[0][z.S[i]],pos[0][z.S[i+z.j]]});
  }
 }
 void set_sign(int v,int x,int s){
  int& old=signs[v][x];if(old==UNKNOWN){old=s;changes++;}else if(old!=s)conflict=true;
 }
 void lower(int v,int i,int lo){
  auto& b=bounds[v][i];if(b.lo==b.hi){if(b.lo<=lo)conflict=true;return;}
  int next=max(b.lo,lo);if(next>=b.hi){conflict=true;return;}if(next!=b.lo){b.lo=next;changes++;}
 }
 void upper(int v,int i,int hi){
  auto& b=bounds[v][i];if(b.lo==b.hi){if(b.lo>=hi)conflict=true;return;}
  int next=min(b.hi,hi);if(b.lo>=next){conflict=true;return;}if(next!=b.hi){b.hi=next;changes++;}
 }
 void run(){
  while(!conflict){int before=changes;rounds++;
   for(auto r:relations){auto a=bounds[r.a][r.i],b=bounds[r.b][r.k];
    if(a.lo==a.hi){if(b.lo==b.hi){if(!(a.lo<b.lo))conflict=true;}else lower(r.b,r.k,a.lo);}
    else if(b.lo==b.hi)upper(r.a,r.i,b.lo);
    else {upper(r.a,r.i,b.hi);lower(r.b,r.k,a.lo);}
    if(conflict)return;
   }
   for(int v=0;v<(int)nodes.size();v++)if(!bounds[v].empty()){
    int n=bounds[v].size();
    for(int x=0;x<POINTS;x++){
     bool fixed=false;int mn=0,mx=0;
     for(auto b:bounds[v]){fixed|=(b.lo==x&&b.hi==x);mn+=(b.lo==b.hi?b.hi<x:b.hi<=x);mx+=b.lo<x;}
     if(fixed){set_sign(v,x,0);if(conflict)return;continue;}
     if(mn==mx){set_sign(v,x,(n-mn)%2?-1:1);if(conflict)return;continue;}
     int s=signs[v][x];if(s==UNKNOWN||s==0)continue;
     int first=n+1,last=-1;for(int k=mn;k<=mx;k++)if(((n-k)%2?-1:1)==s){first=min(first,k);last=max(last,k);}
     if(last<0){conflict=true;return;}
     for(int i=0;i<first;i++)upper(v,i,x);
     for(int i=last;i<n;i++)lower(v,i,x);
     if(conflict)return;
    }
   }
   for(auto& p:products)for(int x=0;x<POINTS;x++){
    int unknown=0,a=-1,b=-1,nonzero=0;
    for(auto term:p.terms){int sa=signs[term.first][x],sb=signs[term.second][x];
     if(sa==0||sb==0)continue;
     if(sa==UNKNOWN||sb==UNKNOWN){unknown++;a=term.first;b=term.second;}
     else nonzero|=(sa*sb>0?1:2);
    }
    if(nonzero==3)continue;
    int t=nonzero==1?1:(nonzero==2?-1:0);
    if(!unknown){set_sign(p.parent,x,t);if(conflict)return;continue;}
    if(unknown!=1)continue;
    int s=signs[p.parent][x];if(s==UNKNOWN)continue;int u;
    if(t==0)u=s;else if(s==0)u=-t;else if(s!=t)u=s;else continue;
    int sa=signs[a][x],sb=signs[b][x];if(sa!=UNKNOWN)set_sign(b,x,u*sa);else if(sb!=UNKNOWN)set_sign(a,x,u*sb);
    if(conflict)return;
   }
   if(changes==before)return;
  }
 }
 bool rejected(const WordTypes& types){
  run();if(conflict)return true;
  for(int mask:sextics){vector<Bound> flat;
   for(int j=0;j<6;j++){auto& row=bounds[index_node.at({mask,j})];flat.insert(flat.end(),row.begin(),row.end());}
   if(!types.compatible(flat))return true;
  }
  return false;
 }
};

int main(int argc,char** argv){
 try{
  if(argc<6)throw runtime_error("usage: factor_signs_exact input_words sextic_words start stride output [limit]");
  initialize();WordTypes types(argv[2]);int start=stoi(argv[3]),stride=stoi(argv[4]);long long limit=argc>6?stoll(argv[6]):0;
  ifstream input(argv[1]);ofstream output(argv[5]);if(!input||!output)throw runtime_error("File open failed");
  string w;long long i=0,processed=0,excluded=0;auto t=chrono::steady_clock::now();
  while(input>>w){long long idx=i++;if(idx<start||(idx-start)%stride)continue;
   Propagation p(w);bool reject=p.rejected(types);processed++;
   if(reject){excluded++;output<<w<<'\n';output.flush();}
   if(processed%1000==0)cerr<<"processed "<<processed<<" excluded "<<excluded<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<'\n';
   if(limit&&processed>=limit)break;
  }
  cout<<"{\"processed\":"<<processed<<",\"excluded_pairs\":"<<excluded<<",\"seconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<"}"<<endl;
 }catch(const exception& e){cerr<<e.what()<<endl;return 1;}
}
