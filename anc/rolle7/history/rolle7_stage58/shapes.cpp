#define PARTITIONS_ONLY
#include "partition.cpp"
#include <numeric>
struct Shape{string name;Direction r;};
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int> targets;load(cin,targets);
    ifstream f(argv[1]);string name;int degree;vector<Shape> shapes;
    while(f>>name>>degree){
        Shape a;a.name=name;auto&r=a.r;r.blocks=true;r.k=degree;r.m=2;r.drop=name[0]=='D';bool integ=name[0]=='I';if(integ)f>>r.m;
        for(int j=0;j<=r.m;j++)for(int d=0;d<7;d++)f>>r.lower[j][d]>>r.upper[j][d];
        for(int j=0;j<r.m;j++)for(int d=0;d<7;d++){int l,v;f>>l>>v;r.locked[j][d]=integ?(l==0&&v==0):bool(l);r.acrossLow[j][d]=integ?l:v;r.acrossHigh[j][d]=v;}
        shapes.push_back(a);
    }
    int trials=stoi(argv[2]),offset=stoi(argv[3]),stride=stoi(argv[4]),cap=stoi(argv[5]);int seed=stoi(argv[6]);
    if(argc>7){string s;targets.clear();while(cin>>s)targets.push_back(id.at(s));}
    vector<int> order(shapes.size());iota(order.begin(),order.end(),0);
    for(int u=offset;u<(int)targets.size();u+=stride){
        int w=targets[u];mt19937_64 gen(seed+w-knownCount);bool done=false;shuffle(order.begin(),order.end(),gen);
        for(int idx:order){
            auto&r=shapes[idx].r;Partitions part(words[w],r,false);auto n=part.ways[0][0];if(!n)continue;
            uint64_t rank=gen()%n,step=1+gen()%n;while(gcd(n,step)>1)step++;
            for(uint64_t j=0;j<min((uint64_t)trials,n);j++){
                Points a=part.select(r.m,rank);rank=(rank+step)%n;
                int count=explore(w,r,a,cap);
                if(count>0){cout<<words[w].s<<" "<<shapes[idx].name<<" 1 "<<count;for(int h=0;h<r.m;h++)cout<<" "<<(int)a[h];cout<<endl;done=true;break;}
            }
            if(done)break;
        }
    }
}
