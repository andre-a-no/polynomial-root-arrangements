using I55=__int128_t;
using V55=std::array<I55,8>;
struct Range55{I55 l,h;};
struct Curve55{
    std::array<int,5> s;std::array<I55,7> c{};std::array<I55,5> ext;
    explicit Curve55(std::array<int,5> roots):s(roots){
#ifdef VERIFY55
        for(int subset=0;subset<32;subset++){int deg=6;I55 z=1;for(int j=0;j<5;j++)if(subset&(1<<j)){z*=-s[j];deg--;}c[deg]+=z*(420/deg);}
#else
        std::array<I55,6> p{};p[0]=1;
        for(int i=0;i<5;i++){for(int k=i+1;k>0;k--)p[k]=p[k-1]-s[i]*p[k];p[0]*=-s[i];}
        for(int k=0;k<6;k++)c[k+1]=420/(k+1)*p[k];
#endif
        for(int j=0;j<5;j++)ext[j]=eval(s[j]);
    }
    I55 eval(int x)const{I55 y=0;for(int j=6;j>=1;j--)y=(y+c[j])*x;return y;}
    Range55 range(int l,int h)const{
        auto a=eval(l),b=eval(h);Range55 r{std::min(a,b),std::max(a,b)};
        for(int j=0;j<5;j++)if(l<=s[j]&&s[j]<=h){r.l=std::min(r.l,ext[j]);r.h=std::max(r.h,ext[j]);}return r;
    }
    Range55 mean(int L,int U,int l,int h)const{
        constexpr int wt[7]={41,216,27,272,27,216,41};
        Range55 out{};
        if(L==l&&U==h){auto v=range(L,U);return {840*v.l,840*v.h};}
        for(int i=0;i<7;i++){
            int a=(6-i)*L+i*l,b=(6-i)*U+i*h;auto z=range(a/6-(a%6<0),b/6+(b%6>0));
            out.l+=wt[i]*z.l;out.h+=wt[i]*z.h;
        }return out;
    }
};
using Coords55=std::array<int,21>;
struct Test55{int a,b,sign;};
struct Oracle55{
    std::vector<Curve55> curves;std::vector<Test55> tests;std::array<int,6> qslot{};
    Coords55 initialL{},initialH{};std::array<int,21> signP{},signQ{};std::array<long double,7> central{};
    Oracle55(std::array<int,15> lo,std::array<int,15> hi,int qm,int pm,const std::array<int,5>& ids){
        int n=0,j=0;bool old=true;
        for(int i=0;i<=15;i++){
            bool now=i==15||((qm>>i)&1);
            if(now!=old){
                qslot[j]=n;signP[n]=j%2?-1:1;signQ[n]=0;
                initialL[n]=i?lo[i-1]:-32768;initialH[n]=i<15?hi[i]:98304;j++;n++;
            }
            if(i<15){initialL[n]=lo[i];initialH[n]=hi[i];signP[n]=(pm>>i)&1?1:-1;signQ[n]=now?1:-1;n++;}old=now;
        }
        if(j!=6||n!=21)throw std::runtime_error("invalid derivative signature");
        for(int v=0;v<8;v++){
            std::array<int,5>s{0,0,0,0,65536};
            for(int i=1;i<4;i++)s[i]=(v&(1<<(i-1)))?hi[ids[i]]:lo[ids[i]];
            curves.emplace_back(s);
            for(int d=1;d<=6;d++)central[d]+=(long double)curves.back().c[d]/8;
        }
        for(int i=0;i<21;i++){
            tests.push_back({i,i,signQ[i]});
            for(int j=i+1;j<21;j++)if(signP[i]!=signP[j])tests.push_back({i,j,signP[j]});
        }
    }
    static bool excludes(const V55& l,const V55& h){
        // All comparisons represented by the masks are strict except equality at Q roots.
        for(int j=0;j<8;j++)if(l[j]<=h[j])return false;return true;
    }
    static long double score(const V55& v){long double z=0;for(auto a:v)z+=(long double)a;return z;}
    bool solve(Coords55 L,Coords55 H,const V55* inheritedL,const V55* inheritedH,int depth)const{
        V55 low{},high{};low.fill(-(I55(1)<<121));high.fill(I55(1)<<121);
        if(inheritedL)low=*inheritedL;if(inheritedH)high=*inheritedH;
        for(int sweep=0;sweep<3;sweep++){
            std::array<long double,21>x,g,f;
            for(int i=0;i<21;i++){
                x[i]=(L[i]+H[i])/2.L;g[i]=f[i]=0;
                for(int d=6;d>0;d--){g[i]=(g[i]+central[d])*x[i];f[i]=(f[i]+central[d]/(d+1))*x[i];}f[i]*=x[i];
            }
            using Pair=std::pair<long double,int>;std::vector<Pair> a,b;
            for(int i=0;i<(int)tests.size();i++){auto t=tests[i];
                long double val=t.a==t.b||x[t.a]==x[t.b]?g[t.a]:(f[t.b]-f[t.a])/(x[t.b]-x[t.a]);
                if(t.sign<=0)a.push_back({-val,i});if(t.sign>=0)b.push_back({val,i});}
            auto take=[](std::vector<Pair>& p){int k=std::min<int>(4,p.size());std::partial_sort(p.begin(),p.begin()+k,p.end());p.resize(k);};
            take(a);take(b);std::vector<V55> lower{low},upper{high};
            for(int side=0;side<2;side++)for(auto [rank,index]:(side?b:a)){
                auto t=tests[index];V55 plane;
                for(int j=0;j<8;j++){auto z=curves[j].mean(L[t.a],H[t.a],L[t.b],H[t.b]);plane[j]=side?z.h:z.l;}
                (side?upper:lower).push_back(plane);
            }
            for(auto& d:lower)for(auto& u:upper)if(excludes(d,u))return true;
            low=*std::max_element(lower.begin(),lower.end(),[](auto& a,auto& b){return score(a)<score(b);});
            high=*std::min_element(upper.begin(),upper.end(),[](auto& a,auto& b){return score(a)<score(b);});
            bool changed=false;
            for(int i:qslot){
                if(H[i]-L[i]<2)continue;
                int left=L[i],right=H[i],m=(left+right)/2;
                for(int side=0;side<2;side++){
                    int l=side?m:left,h=side?right:m;V55 a,b;
                    for(int j=0;j<8;j++){auto z=curves[j].range(l,h);a[j]=840*z.l;b[j]=840*z.h;}
                    bool bad=false;
                    for(auto& d:lower)if(excludes(d,b)){bad=true;break;}
                    if(!bad)for(auto& u:upper)if(excludes(a,u)){bad=true;break;}
                    if(bad){if(side)H[i]=m;else L[i]=m;changed=true;}
                }
            }
            for(int i=1;i<21;i++)L[i]=std::max(L[i],L[i-1]);
            for(int i=19;i>=0;i--)H[i]=std::min(H[i],H[i+1]);
            for(int i=0;i<21;i++)if(L[i]>H[i]||(i&&L[i-1]>=H[i]))return true;
            if(!changed)break;
        }
        if(depth<=0)return false;
        V55 cut;for(int j=0;j<8;j++)cut[j]=low[j]/2+high[j]/2;
        return solve(L,H,&low,&cut,depth-1)&&solve(L,H,&cut,&high,depth-1);
    }
};
