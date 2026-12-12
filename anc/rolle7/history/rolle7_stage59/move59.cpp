#define POLAR_LIBRARY
#include "polar59.cpp"
#include <tuple>
// Each four-tuple contains the numerator and denominator for the two velocities.
using Ratios=array<int,4>;
int motion(const Word&w,int i,int rank){
    int j=w.loc[0][rank],d=w.d[i],e=w.d[i+1],dir=j<i?-1:1;
    uint32_t pos=0,neg=0;
    for(int h=0;h<8;h++){
        int dx=h==7?1:parity(7-h-w.prefix[i][h]),dy=h==7?1:parity(7-h-w.prefix[j][h]);
        if(dir<0){dx*=parity(h);dy*=parity(h);}
        if(h!=d && h!=e)(dx>0?pos:neg)|=1u<<h;
        if(h!=0)(dy>0?pos:neg)|=1u<<(h+8);
    }
    auto &c=cone(pos,neg);if(c.empty)return 3;
    int signD=((pos>>(d+1))&1)?1:-1,signE=((pos>>(e+1))&1)?1:-1;
    vector<Ratios> a;int options=3;
    for(int id:c.rays){auto &r=rays[id];
        int A=0,C=0;for(int z=0;z<=d;++z)A-=r.v[z];for(int z=0;z<=e;++z)C-=r.v[z];
        a.push_back({signD*A,signD*(d+1)*r.v[d+1],signE*C,signE*(e+1)*r.v[e+1]});
    }
    for(int h=0;h<(int)a.size()&&options;h++)for(int k=h;k<(int)a.size()&&options;k++){
        auto &x=a[h],&y=a[k];long long val=(1LL*x[0]*y[3]+1LL*y[0]*x[3])-(1LL*x[1]*y[2]+1LL*y[1]*x[2]);
        if(val>0)options&=~1;if(val<0)options&=~2;
    }
    return options;
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int> targets;load(cin,targets);
    ifstream f(argv[1]);array<int,16>a;while(f>>a[0]){
        for(int h=1;h<16;h++)f>>a[h];
        for(int s:{1,-1}){Ray r;for(int h=0;h<16;h++){r.v[h]=s*a[h];if(r.v[h]>0)r.pos|=1u<<h;if(r.v[h]<0)r.neg|=1u<<h;}rays.push_back(r);}
    }
    assert(rays.size()==4110);
    for(int n=knownCount;n<(int)words.size();n++){
        auto&w=words[n];for(int i:w.possible){
            if(w.d[i]==0 || w.d[i+1]==0)continue;
            for(int r=0;r<7;r++){int m=motion(w,i,r);if(m)cout<<w.s<<" "<<i<<" "<<r<<" "<<m<<"\n";}
        }
    }
}
