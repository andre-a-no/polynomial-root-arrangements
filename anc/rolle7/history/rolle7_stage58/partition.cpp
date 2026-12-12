#define MULTI_NO_MAIN
#include "multi.cpp"
#include <numeric>
struct Partitions{
    int lim[8][29]{};
    uint64_t ways[8][30]{};
    Partitions(const Word&w,const Direction&r,bool strong){
        for(int b=r.m;b>=0;--b){
            array<int,29> stop;stop.fill(28);
            for(int i:w.terminal)if(max(-r.lower[b][0]*w.curve[i],-r.upper[b][0]*w.curve[i])>0)stop[i]=min(stop[i],i+2);
            for(int i:w.possible){
                if(!strong && w.neighbor[i]>=knownCount)continue;
                int d=w.d[i],e=w.d[i+1];
                int hi=w.den[i]>0?r.upper[b][d]:-r.lower[b][d],lo=w.den[i+1]>0?r.lower[b][e]:-r.upper[b][e];
                if(hi>lo || (hi==lo&&hi!=0))stop[i]=min(stop[i],i+1);
            }
            int top=28;for(int i=28;i>=0;i--){top=min(top,stop[i]);lim[b][i]=top;}
            if(b==r.m){for(int i=0;i<29;++i)ways[b][i]=(lim[b][i]==28);continue;}
            uint64_t prefix[30]{};
            for(int t=0;t<=28;++t)prefix[t+1]=prefix[t]+ways[b+1][t];
            for(int i=0;i<=28;++i)ways[b][i]=prefix[lim[b][i]+1]-prefix[i];
        }
    }
    Points select(int m,uint64_t rank)const{
        int pos=0;Points a{};
        for(int j=0;j<m;j++){
            for(;pos<=lim[j][j?a[j-1]:0];pos++){
                if(rank<ways[j+1][pos])break;
                rank-=ways[j+1][pos];
            }
            a[j]=pos;
        }
        return a;
    }
};
#ifndef PARTITIONS_ONLY
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int> targets;load(cin,targets);
    ifstream f(argv[1]);string pattern;vector<Direction> directions;
    while(f>>pattern){vector<int> p;for(char c:pattern)p.push_back(c-'0');directions.emplace_back(p,1);directions.emplace_back(p,-1);}
    int trials=stoi(argv[2]),offset=stoi(argv[3]),stride=stoi(argv[4]),cap=stoi(argv[5]);int seed=stoi(argv[6]);
    if(argc>7){string s;targets.clear();while(cin>>s)targets.push_back(id.at(s));}
    for(int u=offset;u<(int)targets.size();u+=stride){
        int w=targets[u];mt19937_64 gen(seed+w-knownCount);bool done=false;shuffle(directions.begin(),directions.end(),gen);
        for(auto&R:directions){
            for(bool strong:{true,false}){
                Partitions part(words[w],R,strong);auto n=part.ways[0][0];if(!n)continue;
                uint64_t rank=gen()%n,step=1+gen()%n;while(gcd(n,step)>1)step++;
                for(uint64_t j=0;j<min((uint64_t)trials,n);j++){
                    Points a=part.select(R.m,rank);rank=(rank+step)%n;
                    int count=explore(w,R,a,cap);
                    if(count>0){cout<<words[w].s<<" ";for(int p:R.p)cout<<p;cout<<" "<<R.sg<<" "<<count;for(int j=0;j<R.m;j++)cout<<" "<<(int)a[j];cout<<endl;done=true;break;}
                }
                if(done)break;
            }
            if(done)break;
        }
    }
}

#endif
