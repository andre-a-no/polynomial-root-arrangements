#define PARTITIONS_ONLY
#include "partition.cpp"
#include <numeric>
struct Template {string name; Direction r;};
int main(int argc,char**argv){
    ios::sync_with_stdio(false); vector<int> targets; load(cin,targets);
    ifstream catalogue(argv[1]);string tail;
    while(catalogue>>tail)sextics.insert(tail);
    assert(sextics.size()==2706);
    vector<Template> modes;
    ifstream file(argv[2]); string name;int degree,marks,exitMode;
    while(file>>name>>degree>>marks>>exitMode){
        Template mode;mode.name=name;auto&r=mode.r;
        r.blocks=true;r.k=degree;r.m=marks;r.drop=exitMode==1;r.cluster=exitMode==2;
        for(int s=0;s<=marks;s++)for(int d=0;d<7;d++)file>>r.lower[s][d]>>r.upper[s][d];
        for(int j=0;j<marks;j++)for(int d=0;d<7;d++){
            int l,h;file>>l>>h;r.acrossLow[j][d]=l;r.acrossHigh[j][d]=h;r.locked[j][d]=(l==0 && h==0);
        }
        modes.push_back(mode);
    }
    const int trials=stoi(argv[3]),first=stoi(argv[4]),stride=stoi(argv[5]),cap=stoi(argv[6]),seed=stoi(argv[7]);
    if(argc>8){targets.clear();string s;while(cin>>s)targets.push_back(id.at(s));}
    vector<int> order(modes.size());iota(order.begin(),order.end(),0);
    for(int u=first;u<(int)targets.size();u+=stride){
        int w=targets[u];mt19937_64 gen(1u*seed+w-knownCount);shuffle(order.begin(),order.end(),gen);
        bool done=false;
        for(int h:order){
            auto&r=modes[h].r;
            for(bool strong:{true,false}){
                Partitions part(words[w],r,strong);auto n=part.ways[0][0];if(!n)continue;
                uint64_t rank=gen()%n,step=1+gen()%n;while(gcd(n,step)>1)step++;
                for(uint64_t j=0;j<min((uint64_t)trials,n);j++){
                    auto a=part.select(r.m,rank);rank=(rank+step)%n;
                    int count=explore(w,r,a,cap);
                    if(count>0){cout<<words[w].s<<" "<<modes[h].name<<" "<<count;for(int z=0;z<r.m;z++)cout<<" "<<(int)a[z];cout<<endl;done=true;break;}
                }
                if(done)break;
            }
            if(done)break;
        }
    }
}
