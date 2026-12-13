using Z54=__int128_t;
bool auditLevel(const All& l,const All& h,const std::array<int,9>& p){
    int t=p[8];if(t<1||t>3)return false;
    auto sign=[&](int i,char d){return arrangement[i]==d?0:std::count(arrangement.begin()+i,arrangement.end(),d)%2?-1:1;};
    for(int k=0;k<4;k++){
        int i=p[2*k],j=p[2*k+1];if(i<0||j<i||j>=28)return false;
        int a=sign(i,'0'),b=sign(j,'0');if(i!=j&&a==b&&a!=0)return false;
        int s=i==j?sign(i,'1'):b-a;if(k%2?s<0:s>0)return false;
    }
    std::vector<int> s;for(int i=0;i<28;i++)if(arrangement[i]=='2')s.push_back(i);
    for(int mask=7;mask>=0;mask--){
        std::array<int,5> r{0,0,0,0,65536};for(int j=1;j<4;j++)r[j]=(mask&(1<<(j-1)))?l[s[j]]:h[s[j]];
        std::array<Z54,7> coeff{};
        for(int subset=0;subset<32;subset++){int deg=6;Z54 v=1;for(int i=0;i<5;i++)if(subset&(1<<i)){deg--;v*=-r[i];}coeff[deg]+=v*(420/deg);}
        auto G=[&](int x){Z54 z=0;for(int k=6;k>0;k--)z=(z+coeff[k])*x;return z;};
        std::array<Z54,5> at;for(int j=0;j<5;j++)at[j]=G(r[j]);
        constexpr int w[7]={41,216,27,272,27,216,41};std::array<Z54,4> levels{};
        for(int k=0;k<4;k++)for(int i=0;i<7;i++){
            int a=p[2*k],b=p[2*k+1];int num=(6-i)*l[a]+i*l[b],den=(6-i)*h[a]+i*h[b];
            int L=num>=0?num/6:-((-num+5)/6),H=den<=0?-((-den)/6):(den+5)/6;
            Z54 x=G(L),y=G(H);Z54 bound=k%2?std::max(x,y):std::min(x,y);
            for(int j=0;j<5;j++)if(r[j]>=L&&r[j]<=H)bound=k%2?std::max(bound,at[j]):std::min(bound,at[j]);
            levels[k]+=w[i]*bound;
        }
        if(t*(levels[0]-levels[1])+(4-t)*(levels[2]-levels[3])<=0)return false;
    }
    return true;
}
