using Height=__int128_t;
struct Trial{int i,x;bool increasing;unsigned high,low;};
bool fiberContract(All& l,All& h){
    unsigned up=0,down=0;std::vector<int> roots,crit;int zeros=7;
    for(int i=0;i<28;i++){
        if(fullWord[i]=='1')crit.push_back(i);
        if(fullWord[i]=='0'){roots.push_back(i);zeros--;up|=1u<<i;down|=1u<<i;}
        else if(zeros%2==0)up|=1u<<i;else down|=1u<<i;
    }
    std::vector<Trial> trials;
    for(int j=0;j<7;j++){
        int i=roots[j],a=l[i],b=h[i];
        if(j>0)a=std::max(a,h[crit[j-1]]);
        if(j<6)b=std::min(b,l[crit[j]]);
        if(a>=b)continue;int x=a+(b-a)/2;
        if(l[i]<x&&x<h[i])trials.push_back({i,x,j%2==0,up,down});
    }
    for(int v=0;v<16;v++){
        bool active=false;for(auto u:trials)active|=bool(u.high|u.low);if(!active)break;
        std::array<int,6> r;
        for(int j=0;j<6;j++)r[j]=j>0&&j<5&&(v&(1<<(j-1)))?h[crit[j]]:l[crit[j]];
        std::array<Height,7> c{};c[0]=1;
        for(int j=0;j<6;j++){for(int k=j+1;k>0;k--)c[k]=c[k-1]-r[j]*c[k];c[0]*=-r[j];}
        for(int j=0;j<=6;j++)c[j]*=420/(j+1);
        auto eval=[&](int t){Height z=c[6];for(int j=5;j>=1;j--)z=z*t+c[j];return z*t*t;};
        std::array<Height,6> pivot;for(int j=0;j<6;j++)pivot[j]=eval(r[j]);
        std::array<Height,28> lo,hi;
        for(int i=0;i<28;i++){
            Height a=eval(l[i]),b=eval(h[i]);lo[i]=std::min(a,b);hi[i]=std::max(a,b);
            for(int j=0;j<6;j++)if(l[i]<r[j]&&r[j]<h[i]){lo[i]=std::min(lo[i],pivot[j]);hi[i]=std::max(hi[i],pivot[j]);}
        }
        for(auto& u:trials){
            Height z=eval(u.x);unsigned mask=u.high|u.low;
            while(mask){int i=__builtin_ctz(mask);mask&=mask-1;
                if(z<hi[i])u.high&=~(1u<<i);
                if(z>lo[i])u.low&=~(1u<<i);
            }
        }
    }
    for(auto u:trials){
        if(u.increasing?u.high:u.low)h[u.i]=std::min(h[u.i],u.x);
        if(u.increasing?u.low:u.high)l[u.i]=std::max(l[u.i],u.x);
        if(l[u.i]>h[u.i])return false;
    }
    return true;
}
