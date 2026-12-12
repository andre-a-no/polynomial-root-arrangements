#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
using std::array;
using Int=__int128_t;
using Polynomial=array<Int,8>;
constexpr int nodes=28;
using Matrix=int[nodes][nodes];

struct Layers {
    int pos[8][7]{}, neg[8][nodes]{}, eq[8][nodes]{};
    explicit Layers(const char* word) {
        int count[8]{};
        for(int i=0;i<nodes;++i){int n=7-(word[i]-'0');assert(n>=1&&n<=7&&count[n]<n);pos[n][count[n]++]=i;}
        for(int n=1;n<=7;++n){
            assert(count[n]==n);
            for(int t=0;t<nodes;++t)for(int j=0;j<n;++j){
                neg[n][t]+=pos[n][j]<t;eq[n][t]+=pos[n][j]==t;
            }
        }
    }
};

Polynomial product(const int* roots,int n,int omit){
    Polynomial p{};p[0]=1;int degree=0;
    for(int i=0;i<n;++i)if(i!=omit){
        int v=roots[i];
        for(int k=degree+1;k>0;--k)p[k]=p[k-1]-v*p[k];
        p[0]*=-v;++degree;
    }
    return p;
}
Polynomial append(const Polynomial& p,int n,int v){
    Polynomial f{};f[0]=-v*p[0];
    for(int k=1;k<=n;++k)f[k]=p[k-1]-v*p[k];
    return f;
}
// Bit d records a failed necessary condition for derivative order d.
unsigned failures(const Polynomial& f,int n,int anchor,bool upper,const Layers& layers){
    unsigned failed=0;int last=1,variations=0,zeros=0;
    for(int d=n-1;d>=1;--d){
        if(!f[d])++zeros;
        else{int s=f[d]>0?1:-1;variations+=s!=last;last=s;zeros=0;}
        int m=n-d,left=layers.neg[m][anchor],equal=layers.eq[m][anchor];
        int need=upper?m-left-equal:left;
        int available=upper?variations:m-variations-zeros;
        if(available<need||available+zeros<need+equal)failed|=1u<<d;
    }
    return failed;
}
int floorRatio(Int a,Int b){if(b<0){a=-a;b=-b;}assert(b>0);return int(a/b-(a%b<0));}
int ceilRatio(Int a,Int b){return -floorRatio(-a,b);}
bool rankSweep(Matrix& bounds,const Layers& layers){
    for(int anchor=0;anchor<nodes;++anchor)for(int n=3;n<=7;++n){
        int lo[7],hi[7];
        for(int i=0;i<n;++i){
            int p=layers.pos[n][i];lo[i]=-bounds[p][anchor];hi[i]=bounds[anchor][p];
            if(lo[i]>hi[i])return false;
        }
        for(bool upper:{false,true}){
            const int* ref=upper?hi:lo;
            if(failures(product(ref,n,-1),n,anchor,upper,layers))return false;
            for(int i=0;i<n;++i){
                if(lo[i]==hi[i])continue;
                int p=layers.pos[n][i];Polynomial rest=product(ref,n,i);
                unsigned bad=failures(append(rest,n,upper?lo[i]:hi[i]),n,anchor,upper,layers);
                for(int d=1;d<n;++d)if(bad&(1u<<d)){
                    int k=d;while(!rest[k-1]&&!rest[k])++k;
                    // A change in the count of nonzero roots through zero forces this threshold.
                    assert(k<n && rest[k]!=0);
                    if(upper)bounds[p][anchor]=std::min(bounds[p][anchor],-floorRatio(rest[k-1],rest[k]));
                    else bounds[anchor][p]=std::min(bounds[anchor][p],ceilRatio(rest[k-1],rest[k]));
                }
            }
        }
    }
    return true;
}
bool closure(Matrix& bounds){
    for(int k=0;k<nodes;++k)for(int i=0;i<nodes;++i){
        if(bounds[i][k]+bounds[k][i]<0)return false;
        for(int j=0;j<nodes;++j)bounds[i][j]=std::min(bounds[i][j],bounds[i][k]+bounds[k][j]);
    }
    for(int i=0;i<nodes;++i)for(int j=i+1;j<nodes;++j)if(bounds[i][j]<=0||bounds[i][j]+bounds[j][i]<0)return false;
    return true;
}
extern "C" int rank62(const char* word,int* data,int rounds){
    Layers layers(word);Matrix bounds{};
    for(int i=0;i<nodes;++i)for(int j=0;j<nodes;++j){
        int b=data[nodes*i+j];assert(std::abs(b)<=65536);bounds[i][j]=b;
    }
    for(int r=0;r<rounds;++r){
        if(!closure(bounds)||!rankSweep(bounds,layers))return 0;
    }
    if(!closure(bounds))return 0;
    for(int i=0;i<nodes;++i)for(int j=0;j<nodes;++j)data[nodes*i+j]=bounds[i][j];
    return 1;
}
