#define MULTI_NO_MAIN
#include "multi.cpp"
#include <map>
#include <numeric>
// Evaluation vectors at x=0 and y=1: derivative divided by d!.
struct Ray {int v[16];uint32_t pos=0,neg=0;};
vector<Ray> rays;
struct Cone {bool empty;vector<int> rays;};
unordered_map<uint64_t,Cone> cache;
const Cone& cone(uint32_t pos,uint32_t neg){
    uint64_t key=((uint64_t)pos<<16)|neg;
    auto it=cache.find(key);if(it!=cache.end())return it->second;
    Cone c;uint32_t used=0;
    for(int id=0;id<(int)rays.size();id++){
        auto &r=rays[id];
        if((r.pos&~pos)||(r.neg&~neg))continue;
        c.rays.push_back(id);used|=(r.pos|r.neg);
    }
    c.empty=used!=(pos|neg);
    return cache.emplace(key,std::move(c)).first->second;
}
int inspect(const Word&w,int i,int span,int j,bool orient){
    int last=i+span,d=w.d[i],e=w.d[i+1],dir=j<i?-1:1;
    uint32_t pos=0,neg=0;
    for(int h=0;h<8;h++){
        int dx=h==7?1:parity(7-h-w.prefix[i][h]),dy=h==7?1:parity(7-h-w.prefix[j][h]);
        if(dir<0){dx*=parity(h);dy*=parity(h);}
        if(h!=d && h!=e)(dx>0?pos:neg)|=1u<<h;
        if(h!=w.d[j])(dy>0?pos:neg)|=1u<<(h+8);
    }
    auto &c=cone(pos,neg);if(c.empty)return 1;
    if(!orient||d==0||e==0||span!=1)return 0;
    long long ac=-(8-d)*(e+1),bc=(8-e)*(d+1);
    int den=((pos>>(d+1))&1)==((pos>>(e+1))&1)?1:-1;
    auto both=[&](const Ray&a,const Ray&b){
        return den*(ac*(1LL*a.v[d-1]*b.v[e+1]+1LL*b.v[d-1]*a.v[e+1])+bc*(1LL*a.v[e-1]*b.v[d+1]+1LL*b.v[e-1]*a.v[d+1]));
    };
    vector<long long> diag;
    for(int id:c.rays){auto &a=rays[id];long long q=both(a,a);if(q>0)return 0;diag.push_back(q);}
    for(int m=0;m<(int)c.rays.size();m++)for(int p=m+1;p<(int)c.rays.size();p++){
        long long pair=both(rays[c.rays[m]],rays[c.rays[p]]);
        if(pair>0 && (__int128)pair*pair>(__int128)diag[m]*diag[p])return 0;
    }
    return 2;
}
#ifndef POLAR_LIBRARY
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int> targets;load(cin,targets);
    ifstream f(argv[1]);array<int,16>a;while(f>>a[0]){
        for(int h=1;h<16;h++)f>>a[h];
        for(int s:{1,-1}){Ray r;for(int h=0;h<16;h++){r.v[h]=s*a[h];if(r.v[h]>0)r.pos|=1u<<h;if(r.v[h]<0)r.neg|=1u<<h;}rays.push_back(r);}
    }
    assert(rays.size()==4110);
    for(int j=knownCount;j<(int)words.size();j++){
        auto&w=words[j];
        auto test=[&](int i,int span){
            int best=0,mark=-1;
            for(int y=0;y<28;y++){
                if(i<=y && y<=i+span)continue;
                int res=inspect(w,i,span,y,span==1);
                if(res==1){best=res;mark=y;break;}
                if(res==2){best=res;mark=y;}
            }
            if(best)cout<<w.s<<" "<<i<<" "<<span<<" "<<mark<<" "<<best<<"\n";
        };
        for(int i:w.terminal)test(i,2);for(int i:w.possible)test(i,1);
    }
}

#endif
