#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using ll=long long;using Wide=__int128_t;
constexpr int N=28,Q=65536,G=256;constexpr ll INV=1LL<<40,INF=1LL<<53;
struct Box{int u[N][N]{};};
struct Term{int a,b;ll c;};
using Row=vector<Term>;
vector<Row> linear,quadratic;string w;vector<int> layer[8];int countN,cap;bool checking=false;
vector<array<int,3>> proof;size_t cursor=0;
ll up(ll a,ll b){assert(b>0);return a/b+(a%b>0);}
ll down(ll a,ll b){assert(b>0);return a/b-(a%b<0);}
ll floorroot(ll a){assert(a>=0);ll q=sqrt((long double)a);while((q+1)*(q+1)<=a)++q;while(q*q>a)--q;return q;}
int lo(const Box&z,int a,int b){return -z.u[b][a];}
bool paths(Box&z){
 for(int k=0;k<N;++k)for(int i=0;i<N;++i){
  if(z.u[i][k]+z.u[k][i]<0)return false;
  for(int j=0;j<N;++j)z.u[i][j]=min(z.u[i][j],z.u[i][k]+z.u[k][j]);
 }
 for(int i=0;i<N;++i)for(int j=i+1;j<N;++j)if(z.u[i][j]<=0||lo(z,i,j)>z.u[i][j])return false;
 return true;
}
bool positive(Box&z,const Row&r){
 ll top=0;for(auto [a,b,c]:r)top+=c*z.u[a][b];
 if(top<0)return false;
 for(auto [a,b,c]:r)z.u[b][a]=min<ll>(z.u[b][a],-z.u[a][b]+up(top,c));
 return true;
}
bool squares(Box&z,const Row&r){
 ll top=0;for(auto [a,b,c]:r){ll x=c>0?z.u[a][b]:max(0,lo(z,a,b));top+=c*x*x;}
 if(top<0)return false;
 for(auto [a,b,c]:r){
  if(c>0){ll t=z.u[a][b];ll v=t*t-up(top,c);if(v>0)z.u[b][a]=min<ll>(z.u[b][a],-floorroot(v));}
  else {ll t=max(0,lo(z,a,b));ll v=t*t+up(top,-c);ll u=floorroot(v);z.u[a][b]=min<ll>(z.u[a][b],u+(u*u<v));}
 }
 return true;
}
bool secular(Box&z,int n){
 const auto&xs=layer[n];const auto&ys=layer[n-1];
 for(int j=0;j<n-1;j++){
  const int y=ys[j];ll L[2]{},H[2]{},l[7],h[7];int left[7],right[7];
  for(int i=0;i<n;++i){int s=i>j;int a=min(y,xs[i]),b=max(y,xs[i]);left[i]=a;right[i]=b;
   int v=z.u[a][b],t=lo(z,a,b);if(v<=0||t>v)return false;
   l[i]=INV/v;h[i]=t>0?up(INV,t):INF;L[s]+=l[i];H[s]+=h[i];
  }
  if(L[0]>H[1]||L[1]>H[0])return false;
  for(int i=0;i<n;++i){int s=i>j,a=left[i],b=right[i];
   // An infinite upper enclosure is treated as genuinely unbounded.
   ll v=H[1-s]>=INF?INF:H[1-s]-(L[s]-l[i]);
   ll t=(H[s]-h[i]>=INF)?0:L[1-s]-(H[s]-h[i]);
   if(v<=0)return false;
   z.u[b][a]=min<ll>(z.u[b][a],-INV/v);
   if(t>0)z.u[a][b]=min<ll>(z.u[a][b],up(INV,t));
  }
 }return true;
}
struct Interval {Wide l,h;};
Interval mult(Interval a,Interval b){array<Wide,4> v={a.l*b.l,a.h*b.h,a.l*b.h,a.h*b.l};return {*min_element(v.begin(),v.end()),*max_element(v.begin(),v.end())};}
int binom(int n,int j){int a=1;for(int k=1;k<=j;k++)a=a*(n+1-k)/k;return a;}
bool vieta(const Box&z){
 for(int t=0;t<N;t++){Interval ref[8]{};int dl[8]{},dh[8]{};
  for(int n=1;n<=7;n++){
   Interval c[8]{};c[0]={1,1};int deg=0;
   for(int a:layer[n]){Interval x={-z.u[t][a],z.u[a][t]};for(int m=++deg;m>=1;m--){auto v=mult(x,c[m-1]);c[m].l+=v.l;c[m].h+=v.h;}}
   for(int m=1;m<=n;m++){int d=binom(n,m);
    if(!dl[m]){ref[m]=c[m];dl[m]=dh[m]=d;continue;}
    if(c[m].l*dh[m]>ref[m].h*d||c[m].h*dl[m]<ref[m].l*d)return false;
    if(c[m].l*dl[m]>ref[m].l*d){ref[m].l=c[m].l;dl[m]=d;}
    if(c[m].h*dh[m]<ref[m].h*d){ref[m].h=c[m].h;dh[m]=d;}
   }
  }
 }return true;
}
struct Window {int a,b,k,sg;vector<int> left,right;};
vector<Window>windows;
int fac[]={1,1,2,6,24,120,720};
ll rat(int k,int a,int b,const Box& z,bool upper){
 int x=min(k,a),y=max(k,a),l=max(0,lo(z,x,y)),h=z.u[x][y];x=min(a,b);y=max(a,b);
 int wL=max(0,lo(z,x,y)),wH=z.u[x][y];if(upper)return h+wL>0?up(G*ll(h),h+wL):G;
 return l+wH>0?G*ll(l)/(l+wH):0;
}
int meanbound(const Window&w,const Box&z,bool upper){
 ll C[7]={1};int n=0;
 auto add=[&](ll a,ll b){n++;for(int i=n;i>=0;i--)C[i]=(i<n?a*C[i]:0)+(i?b*C[i-1]:0);};
 for(auto x:w.left)add(rat(x,w.a,w.b,z,!upper),G);
 for(auto x:w.right)add(G,rat(x,w.b,w.a,z,upper));
 Wide num=0,den=0;for(int i=0;i<=n;i++){Wide c=(Wide)C[i]*fac[i]*fac[n-i];num+=(i+1)*c;den+=c;}num*=Q;den*=n+2;
 assert(den>0);return (int)((num+(upper?den-1:0))/den);
}
bool means(Box&z){
 for(auto&v:windows){auto [a,b,k,sg,ls,rs]=v;
  for(int dir=0;dir<2;dir++){
   if((sg>0&&!dir)||(sg<0&&dir))continue;
   int p=meanbound(v,z,dir);int s=a,t=b;
   // For an upper bound on (k-a)/(b-a), reverse the interval to use its complementary lower bound.
   if(dir){swap(s,t);p=Q-p;}
   auto dist=[](int a,int b){return pair<int,int>(min(a,b),max(a,b));};
   auto [la,lb]=dist(s,k);auto [ra,rb]=dist(k,t);
   // (Q-p)*left >= p*right and left >= p*(b-a)/Q.
   if(p>0){
    z.u[lb][la]=min<ll>(z.u[lb][la],-down((ll)p*max(0,lo(z,a,b)),Q));
    z.u[ra][rb]=min<ll>(z.u[ra][rb],up((ll)(Q-p)*z.u[la][lb],p));
    z.u[a][b]=min<ll>(z.u[a][b],up((ll)Q*z.u[la][lb],p));
   }
   if(Q-p>0){
    z.u[lb][la]=min<ll>(z.u[lb][la],-down((ll)p*max(0,lo(z,ra,rb)),Q-p));
    z.u[ra][rb]=min<ll>(z.u[ra][rb],up((ll)(Q-p)*z.u[a][b],Q));
   }
   if(z.u[la][lb]<=0||z.u[ra][rb]<=0||lo(z,la,lb)>z.u[la][lb]||lo(z,ra,rb)>z.u[ra][rb])return false;
  }
 }return true;
}
bool contract(Box&z){
 for(int k=0;k<4;k++){
  if(!paths(z))return false;
  for(auto&r:linear)if(!positive(z,r))return false;
  if(!paths(z))return false;
  for(auto&r:quadratic)if(!squares(z,r))return false;
  if(!paths(z))return false;
  for(int n=3;n<=7;n++)if(!secular(z,n))return false;
  if(!paths(z)||!means(z))return false;
 }
 return paths(z)&&vieta(z);
}
bool visit(Box z){
 ++countN;if(!checking&&countN>cap)return false;const bool ok=contract(z);
 if(checking){
  if(cursor>=proof.size())return false;auto [a,b,m]=proof[cursor++];
  if(a<0)return !ok;if(!ok||a>=b||b>=N||m<=lo(z,a,b)||m>=z.u[a][b])return false;
  Box h=z;z.u[a][b]=m;h.u[b][a]=-m;return visit(z)&&visit(h);
 }
 if(!ok){proof.push_back({-1,0,0});return true;}
 int a=-1,b=-1,m=0;double best=0;
 for(int i=0;i<27;i++)for(int j=i+1;j<28;j++){
  double weight=(w[i]=='2'&&w[j]=='2')?1.7:(w[i]=='1'&&w[j]=='1')?1.1:(w[i]=='4'&&w[j]=='5')?.95:.76;
  double sc=weight*(z.u[i][j]-lo(z,i,j))/(.075*Q+z.u[i][j]);if(z.u[i][j]-lo(z,i,j)>1&&sc>best){a=i;b=j;m=(z.u[i][j]+lo(z,i,j))/2;best=sc;}
 }
 if(a<0)return false;proof.push_back({a,b,m});Box h=z;z.u[a][b]=m;h.u[b][a]=-m;return visit(z)&&visit(h);
}
void setup(){
 for(int i=0;i<N;i++)layer[7-(w[i]-'0')].push_back(i);
 int mid=layer[1][0],l=layer[2][0],r=layer[2][1];
 for(int n=3;n<=7;n++)for(int t=0;t<N;t++){
  Row row;auto add=[&](int a,int b,int c){if(a!=b)row.push_back({min(a,b),max(a,b),c});};
  for(auto j:layer[n])add(t,j,4);add(t,mid,-4*n);add(l,r,-n*(n-1));quadratic.push_back(row);
  for(auto&v:row)v.c=-v.c;quadratic.push_back(row);
 }
 for(int n=2;n<=7;n++)for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
  int s[2]{};for(int j=0;j<2;j++){int t=j?b:a;s[j]=1;for(int x:layer[n])if(x==t){s[j]=0;break;}else if(x>t)s[j]=-s[j];}
  if(s[0]==s[1]&&s[0])continue;
  Window k{a,b,-1,s[1]-s[0]};int nn=0;
  for(int x:layer[n-1]){if(x<=a)k.left.push_back(x);else if(x>=b)k.right.push_back(x);else{k.k=x;nn++;}}
  if(nn==1){if(k.right.size()%2)k.sg=-k.sg;windows.push_back(k);}
 }
}
int main(int argc,char**argv){
 ifstream f(argv[1]);f>>w;assert(w.size()==28);Box z{};for(auto& r:z.u)for(int&v:r)f>>v;
 int nr;f>>nr;while(nr--){int n;f>>n;Row r(n);for(auto&v:r)f>>v.a>>v.b>>v.c;linear.push_back(r);}assert(f);setup();
 if(string(argv[2])=="check"){checking=true;ifstream in(argv[3]);array<int,3> a;while(in>>a[0]>>a[1]>>a[2])proof.push_back(a);if(!visit(z)||cursor!=proof.size())return 2;cout<<countN<<"\n";}
 else{cap=stoi(argv[2]);if(visit(z)){ofstream o(argv[3]);for(auto [a,b,m]:proof)o<<a<<" "<<b<<" "<<m<<"\n";}}
}
