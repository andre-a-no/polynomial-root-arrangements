bool fiberAudit(All& l,All& h){
    using Z=__int128_t;
    std::vector<int> q,p;All signs{};
    for(int i=0;i<28;i++){
        if(arrangement[i]=='0')p.push_back(i);
        else{signs[i]=std::count(arrangement.begin()+i,arrangement.end(),'0')%2?-1:1;
            if(arrangement[i]=='1')q.push_back(i);}
    }
    struct Proposal{int marker,t,k;std::vector<int> upper,lower;};
    std::vector<Proposal> work;
    for(int k=0;k<7;k++){
        int j=p[k],x=std::max(l[j],k?h[q[k-1]]:l[j]),y=std::min(h[j],k<6?l[q[k]]:h[j]);
        if(y<=x)continue;int t=x+(y-x)/2;if(t<=l[j]||t>=h[j])continue;
        Proposal item{j,t,k,{},{}};
        for(int z=0;z<28;z++){if(signs[z]>=0)item.upper.push_back(z);if(signs[z]<=0)item.lower.push_back(z);}
        work.push_back(item);
    }
    for(int v=15;v>=0;v--){
        if(std::none_of(work.begin(),work.end(),[](auto& a){return !a.upper.empty()||!a.lower.empty();}))break;
        std::array<int,6> s{0,0,0,0,0,65536};for(int j=0;j<4;j++)s[j+1]=(v&(1<<j))?l[q[j+1]]:h[q[j+1]];
        std::array<Z,6> beta{};
        for(int set=0;set<32;set++){
            int power=5;Z z=1;for(int j=0;j<5;j++)if(set&(1<<j)){z*=-s[j+1];power--;}
            beta[power]+=z*(420/(power+2));
        }
        auto primitive=[&](int x){Z z=0;for(int j=5;j>=0;j--)z=z*x+beta[j];return z*x*x;};
        std::array<Z,6> at;for(int j=0;j<6;j++)at[j]=primitive(s[j]);
        std::array<Z,28> bot,top;for(int j=0;j<28;j++){
            auto a=primitive(l[j]),b=primitive(h[j]);bot[j]=std::min(a,b);top[j]=std::max(a,b);
            for(int k=0;k<6;k++)if(l[j]<=s[k]&&s[k]<=h[j]){bot[j]=std::min(bot[j],at[k]);top[j]=std::max(top[j],at[k]);}
        }
        for(auto& item:work){
            Z z=primitive(item.t);
            auto& u=item.upper;u.erase(std::remove_if(u.begin(),u.end(),[&](int j){return top[j]>z;}),u.end());
            auto& d=item.lower;d.erase(std::remove_if(d.begin(),d.end(),[&](int j){return bot[j]<z;}),d.end());
        }
    }
    for(auto& item:work){
        bool above=!item.upper.empty(),below=!item.lower.empty();
        if(item.k%2)std::swap(above,below);
        if(above)h[item.marker]=item.t;
        if(below)l[item.marker]=item.t;
    }
    for(int j=0;j<28;j++)if(l[j]>h[j])return false;
    return true;
}
