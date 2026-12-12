struct LevelTrial {int a,b;};
using Evidence54=std::array<int,9>;
using H54=__int128_t;
struct LevelBounds {H54 lo,hi;};
struct Height54 {
    std::array<int,5> s;
    std::array<H54,7> c{};std::array<H54,5> extreme;
    explicit Height54(std::array<int,5> roots):s(roots){
        std::array<H54,6> poly{};poly[0]=1;
        for(int j=0;j<5;j++){for(int k=j+1;k>0;k--)poly[k]=poly[k-1]-s[j]*poly[k];poly[0]*=-s[j];}
        for(int k=0;k<6;k++)c[k+1]=420/(k+1)*poly[k];
        for(int j=0;j<5;j++)extreme[j]=eval(s[j]);
    }
    H54 eval(int x) const {H54 v=0;for(int j=6;j>=1;j--)v=(v+c[j])*x;return v;}
    LevelBounds range(int l,int h)const{
        H54 a=eval(l),b=eval(h);LevelBounds r{std::min(a,b),std::max(a,b)};
        for(int j=0;j<5;j++)if(l<s[j]&&s[j]<h){r.lo=std::min(r.lo,extreme[j]);r.hi=std::max(r.hi,extreme[j]);}return r;
    }
    LevelBounds form(LevelTrial f,const All& L,const All& H)const{
        int a=f.a,b=f.b;if(a==b){auto r=range(L[a],H[a]);return {840*r.lo,840*r.hi};}
        constexpr int wt[7]={41,216,27,272,27,216,41};LevelBounds r{0,0};
        for(int k=0;k<=6;k++){
            int u=(6-k)*L[a]+k*L[b],z=(6-k)*H[a]+k*H[b];auto v=range(u/6-(u%6<0),z/6+(z%6>0));
            r.lo+=wt[k]*v.lo;r.hi+=wt[k]*v.hi;
        }return r;
    }
};
bool levelCut(const All& L,const All& H,Evidence54& proof){
    std::array<int,5> sl{},su{};All ps{},qs{};int p=0,q=0,k=5;
    for(int i=27;i>=0;i--){
        ps[i]=(fullWord[i]=='0'?0:p%2?-1:1);qs[i]=(fullWord[i]=='1'?0:q%2?-1:1);
        p+=fullWord[i]=='0';q+=fullWord[i]=='1';
        if(fullWord[i]=='2'){--k;sl[k]=L[i];su[k]=H[i];}
    }
    std::array<long double,28> x{},g{},j{};std::array<long double,6> poly{};poly[0]=1;
    for(int i=0;i<5;i++){long double r=(sl[i]+su[i])/131072.L;for(int k=i+1;k>=0;k--)poly[k]=(k?poly[k-1]:0)-r*poly[k];}
    for(int i=0;i<28;i++){
        x[i]=(L[i]+H[i])/131072.L;
        for(int k=5;k>=0;k--){g[i]=g[i]*x[i]+poly[k]/(k+1);j[i]=j[i]*x[i]+poly[k]/((k+1)*(k+2));}
        g[i]*=x[i];j[i]*=x[i]*x[i];
    }
    using Ranked=std::pair<long double,std::pair<int,int>>;std::vector<Ranked> down,up;
    for(int a=0;a<28;a++)for(int b=a;b<28;b++){
        if(a!=b&&ps[a]==ps[b]&&ps[a]!=0)continue;
        int direction=a==b?qs[a]:ps[b]-ps[a];
        long double v=(a==b||x[b]-x[a]<1e-10L)?g[a]:(j[b]-j[a])/(x[b]-x[a]);
        if(direction<=0)down.push_back({-v,{a,b}});if(direction>=0)up.push_back({v,{a,b}});
    }
    constexpr int K=4;
    std::partial_sort(down.begin(),down.begin()+K,down.end());std::partial_sort(up.begin(),up.begin()+K,up.end());
    std::array<std::array<H54,8>,K*K> delta;
    for(int v=0;v<8;v++){
        std::array<int,5> roots=sl;for(int j=1;j<4;j++)if(v&(1<<(j-1)))roots[j]=su[j];
        Height54 vert(roots);std::array<H54,K>d,u;
        for(int n=0;n<K;n++){auto [a,b]=down[n].second;d[n]=vert.form({a,b},L,H).lo;auto [i,j]=up[n].second;u[n]=vert.form({i,j},L,H).hi;}
        for(int i=0;i<K;i++)for(int j=0;j<K;j++)delta[i*K+j][v]=d[i]-u[j];
    }
    auto select=[&](int i,int j,int k,int l,int t){
        auto a=down[i].second,b=up[j].second,c=down[k].second,d=up[l].second;
        proof={a.first,a.second,b.first,b.second,c.first,c.second,d.first,d.second,t};return true;
    };
    for(int k=0;k<K*K;k++)if(*std::min_element(delta[k].begin(),delta[k].end())>0)return select(k/K,k%K,k/K,k%K,2);
    for(int j=0;j<K*K;j++)for(int i=0;i<j;i++)for(int t=1;t<=3;t++){
        bool valid=true;for(int v=0;v<8;v++)if(t*delta[i][v]+(4-t)*delta[j][v]<=0){valid=false;break;}
        if(valid)return select(i/K,i%K,j/K,j%K,t);
    }return false;
}
