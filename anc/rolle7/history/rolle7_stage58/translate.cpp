#define MULTI_NO_MAIN
#include "multi.cpp"
int movingPath(int start,int red){
    using State=pair<int,int>;
    vector<State> queue{{start,red}};unordered_set<uint64_t>seen{(uint64_t(start)<<7)|red};
    for(size_t h=0;h<queue.size();h++){
        auto [n,mask]=queue[h];auto&w=words[n];int nred=__builtin_popcount((unsigned)mask),nblue=7-nred;
        int target=((1<<nred)-1)<<nblue;
        if(mask==target){
            // A real path eventually separates all three groups of points.
            int sa=nblue*(nblue+1)/2,sb=28-nred*(nred+1)/2;array<int,7> left{},right{};
            for(int i=0;i<sa;i++)left[w.d[i]]++;
            for(int i=sb;i<28;i++)right[w.d[i]]++;
            bool ok=true;for(int d=0;d<7;d++)if(left[d]!=max(nblue-d,0)||right[d]!=max(nred-d,0))ok=false;
            if(ok)return 0;
        }
        auto add=[&](int w,int m){if(seen.insert((uint64_t(w)<<7)|m).second)queue.emplace_back(w,m);};
        for(int i:w.terminal){
            int r=6-w.zeros[i];if(((mask>>r)&3)==1)add(n,mask^(3<<r));
        }
        for(int i:w.possible){
            int d=w.d[i],e=w.d[i+1];
            if(d==0 && !(mask&(1<<(6-w.zeros[i]))))continue;
            if(e==0 && (mask&(1<<(6-w.zeros[i+1]))))continue;
            int v=w.neighbor[i];if(v<knownCount)return 0;add(v,mask);
        }
    }
    return seen.size();
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int> targets;load(cin,targets);
    if(argc>1){string s;targets.clear();while(cin>>s)targets.push_back(id.at(s));}
    for(int w:targets){for(int red=1;red<127;red++){int n=movingPath(w,red);if(n){cout<<words[w].s<<" "<<red<<" "<<n<<endl;break;}}}
}
