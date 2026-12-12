#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Wide=__int128_t;
constexpr int N=33,XQ=512,CQ=1<<22;
constexpr int weight[8]={1,0,-1,3,10,33,126,531};
int binom[8][8]{},deg[28],signAt[29][8],budget,visited;
string word;
vector<int> layer[8];
using Bounds=array<int,N>;
struct Box {Bounds l,h;};
struct Term {int i;long long a;};
struct Row {vector<Term> terms;Wide constant;};
vector<Row> fixedRows;
struct Split {int col,val;};
vector<Split> proof;
bool checking=false;
size_t cursor=0;
Wide floor_div(Wide a,Wide b){assert(b>0);return a/b-(a%b<0);}
int safe(Wide x){return x< -1000000000?-1000000000:x>1000000000?1000000000:int(x);}
bool consistent(const Box&z){for(int i=0;i<N;i++)if(z.l[i]>z.h[i])return false;return true;}
bool order(Box&z){
    for(int i=1;i<28;i++)z.l[i]=max(z.l[i],z.l[i-1]);
    for(int i=26;i>=0;i--)z.h[i]=min(z.h[i],z.h[i+1]);
    return consistent(z);
}
bool linear(Box&z){
    for(const Row&r:fixedRows){
        Wide top=r.constant;
        for(auto [i,c]:r.terms)top+=Wide(c)*(c>0?z.h[i]:z.l[i]);
        if(top<0)return false;
        for(auto[i,c]:r.terms){
            if(c>0)z.l[i]=max(z.l[i],z.h[i]-safe((top+c-1)/c));
            else z.h[i]=min(z.h[i],z.l[i]+safe((top-c-1)/(-c)));
        }
    }
    return order(z);
}
using Coeff=array<Wide,6>;
Wide power(Wide x,int d){Wide v=1;while(d--)v*=x;return v;}
Coeff blossom(int n,int k,int l,int h){
    // Bernstein coefficient k of XQ^n*H_n on [l/XQ,h/XQ].
    Wide lp[8]{1},hp[8]{1};
    for(int j=1;j<=n;j++){lp[j]=lp[j-1]*l;hp[j]=hp[j-1]*h;}
    Coeff out{};
    for(int j=0;j<=n;j++){
        if(j==1)continue;
        int r=n-j;Wide value=0;
        for(int a=max(0,r-(n-k));a<=min(k,r);a++)
            value+=binom[k][a]*binom[n-k][r-a]*hp[a]*lp[r-a];
        out[j<3?5:j-3]+=value*weight[j]*power(XQ,j);
    }
    return out;
}
bool half(const Coeff&v,int sign,Wide bound,const Box&src,Box&dest){
    // sign*value >= bound, where bound already includes CQ.
    Wide top=sign*v[5]*CQ-bound;
    for(int j=0;j<5;j++){Wide c=sign*v[j];top+=c*(c>0?src.h[28+j]:src.l[28+j]);}
    if(top<0)return false;
    for(int j=0;j<5;j++){
        Wide c=sign*v[j];int i=28+j;
        if(c>0)dest.l[i]=max(dest.l[i],src.h[i]-safe((top+c-1)/c));
        if(c<0)dest.h[i]=min(dest.h[i],src.l[i]+safe((top-c-1)/(-c)));
    }
    return true;
}
pair<Wide,Wide> relative_product(const Box&z,int i,int n){
    Wide a=1,b=1;
    for(int j:layer[n]){
        if(i==j)return {0,0};
        int l=z.l[i]-z.h[j],h=z.h[i]-z.l[j];
        if(i<j)h=min(h,0);else l=max(l,0);
        Wide v[]={a*l,a*h,b*l,b*h};a=*min_element(v,v+4);b=*max_element(v,v+4);
    }
    return {a*CQ,b*CQ};
}
bool sites(Box&z){
    for(int i=0;i<28;i++)for(int n=3;n<=7;n++){
        Coeff cs[8];for(int k=0;k<=n;k++)cs[k]=blossom(n,k,z.l[i],z.h[i]);
        auto [lo,hi]=relative_product(z,i,n);
        for(int s:{1,-1}){
            Bounds low,high;low.fill(1000000000);high.fill(-1000000000);bool found=false;
            for(int k=0;k<=n;k++){
                Box v=z;if(!half(cs[k],s,s==1?lo:-hi,z,v))continue;found=true;
                for(int c=28;c<N;c++){low[c]=min(low[c],v.l[c]);high[c]=max(high[c],v.h[c]);}
            }
            if(!found)return false;
            for(int c=28;c<N;c++){z.l[c]=low[c];z.h[c]=high[c];}
        }
    }
    return consistent(z);
}
bool sample(Box&z,int t){
    Coeff at[8];bool possible[8][2]{};
    for(int n=1;n<=7;n++){
        at[n]=blossom(n,0,t,t);for(int s:{-1,1}){Box v=z;possible[n][s>0]=half(at[n],s,0,z,v);}
    }
    Bounds low,high;low.fill(1000000000);high.fill(-1000000000);int first=29,last=-1;Box original=z;
    for(int p=0;p<=28;p++){
        if((p&&z.l[p-1]>t)||(p<28&&z.h[p]<t))continue;
        bool ok=true;for(int n=1;n<=7;n++)if(!possible[n][signAt[p][n]>0]){ok=false;break;}
        if(!ok)continue;
        Box v=original;
        for(int sweep=0;sweep<2&&ok;sweep++)for(int n=3;n<=7;n++){
            Box prev=v;if(!half(at[n],signAt[p][n],0,prev,v)){ok=false;break;}
        }
        if(!ok||!consistent(v))continue;
        first=min(first,p);last=max(last,p);
        for(int j=28;j<N;j++){low[j]=min(low[j],v.l[j]);high[j]=max(high[j],v.h[j]);}
    }
    if(last<0)return false;
    for(int j=0;j<first;j++)z.h[j]=min(z.h[j],t);
    for(int j=last;j<28;j++)z.l[j]=max(z.l[j],t);
    for(int j=28;j<N;j++){z.l[j]=low[j];z.h[j]=high[j];}
    return true;
}
bool contract(Box&z){
    for(int k=0;k<8;k++){
        Box before=z;if(!order(z)||!linear(z)||!sites(z))return false;
        vector<int> probes={-XQ,0,XQ};
        for(int i=0;i<28;i++){probes.push_back(z.l[i]);probes.push_back(z.h[i]);probes.push_back((z.l[i]+z.h[i])/2);}
        sort(probes.begin(),probes.end());probes.erase(unique(probes.begin(),probes.end()),probes.end());
        for(int t:probes)if(!sample(z,t))return false;
        if(!order(z))return false;
        if(before.l==z.l&&before.h==z.h)break;
    }
    return true;
}
bool visit(Box z){
    if(!checking&&++visited>budget)return false;
    bool ok=contract(z);
    if(checking){
        if(cursor>=proof.size())return false;
        Split v=proof[cursor++];if(v.col<0)return v.col==-1&&!ok;
        if(!ok||v.col>=N||z.l[v.col]>=v.val||v.val>=z.h[v.col])return false;
        Box b=z;z.h[v.col]=v.val;b.l[v.col]=v.val;return visit(z)&&visit(b);
    }
    if(!ok){proof.push_back({-1,0});return true;}
    double best=0;int idx=-1;
    for(int j=0;j<N;j++){
        if(z.h[j]-z.l[j]<=1)continue;
        double w=j>=28?(j==28?2.:j==29?2.:j==30?1.:.2)/CQ:
                          (deg[j]==3?1.2:deg[j]==4?.65:deg[j]==5?.55:.12)/XQ;
        double value=w*(z.h[j]-z.l[j]);
        if(value>best){best=value;idx=j;}
    }
    if(idx<0)return false;
    int m=z.l[idx]+(z.h[idx]-z.l[idx])/2;proof.push_back({idx,m});
    Box b=z;z.h[idx]=m;b.l[idx]=m;return visit(z)&&visit(b);
}
int main(int argc,char**argv){
    ifstream f(argv[1]);f>>word;assert(word.size()==28);
    for(int n=0;n<8;n++){binom[n][0]=binom[n][n]=1;for(int k=1;k<n;k++)binom[n][k]=binom[n-1][k-1]+binom[n-1][k];}
    Box z;for(int i=0;i<28;i++){deg[i]=7-(word[i]-'0');layer[deg[i]].push_back(i);}
    for(int p=0;p<=28;p++)for(int n=1;n<=7;n++)signAt[p][n]=count_if(layer[n].begin(),layer[n].end(),[&](int i){return i>=p;})%2?-1:1;
    for(int i=0;i<N;i++){f>>z.l[i]>>z.h[i];assert(-6*XQ<=(i<28?z.l[i]:0)&&(i<28?z.h[i]:0)<=6*XQ);if(i>=28)assert(-CQ<=z.l[i]&&z.h[i]<=CQ);}
    int nr;f>>nr;while(nr--){int n;long long c;f>>n>>c;Row r;r.constant=Wide(c)*CQ;while(n--){int i;long long a;f>>i>>a;assert(i>=0&&i<N);r.terms.push_back({i,a*(i<28?CQ/XQ:1LL)});}fixedRows.push_back(r);}assert(f);
    if(string(argv[2])=="probe"){
        if(!contract(z))return 3;
        for(int i=0;i<N;i++)cout<<z.l[i]<<" "<<z.h[i]<<"\n";
        return 0;
    }
    if(string(argv[2])=="check"){
        checking=true;ifstream in(argv[3]);Split v;while(in>>v.col>>v.val)proof.push_back(v);
        if(!visit(z)||cursor!=proof.size())return 2;cout<<cursor<<"\n";
    }else{
        budget=stoi(argv[2]);if(visit(z)){ofstream o(argv[3]);for(auto v:proof)o<<v.col<<" "<<v.val<<"\n";}
    }
}
