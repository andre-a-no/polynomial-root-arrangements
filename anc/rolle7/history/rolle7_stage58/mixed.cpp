#define MULTI_NO_MAIN
#include "multi.cpp"
struct Shape{string name;Direction r;int finite;};
int mixed(int start,const Shape&shape,array<int,2> initial,int cap){
    auto&R=shape.r;auto&src=words[start];int mask=0;array<int,2>ord{},kind{},count{};
    for(int j=0;j<2;j++){int f=initial[j]/2;kind[j]=initial[j]%2?src.d[f]:-1;if(kind[j]>=0)ord[j]=src.ordinal[f];if(kind[j]==0)mask|=1<<j;}
    if(!(shape.finite&(1<<mask)))return 0;
    using Pos=array<int,2>;vector<pair<int,Pos>>q{{start,initial}};auto idkey=[](int n,Pos v){return ((uint64_t(n)<<6)|v[0])<<6|v[1];};
    unordered_set<uint64_t>seen{idkey(start,initial)};
    for(size_t h=0;h<q.size();h++){
        auto [n,v]=q[h];auto&w=words[n];
        auto enqueue=[&](int nn,Pos p){if(seen.insert(idkey(nn,p)).second)q.emplace_back(nn,p);};
        auto owner=[&](int i){return (v[0]==2*i+1?0:v[1]==2*i+1?1:-1);};
        auto region=[&](int i){return (v[0]<2*i+1)+(v[1]<2*i+1);};
        for(int i:w.terminal){
            bool separate=false;for(int j=0;j<2;j++)if(kind[j]<0&&v[j]>2*i+1&&v[j]<2*(i+2)+1)separate=true;
            if(separate)continue;
            int l=owner(i),r=owner(i+2),c=owner(i+1);
            if(l>=0||r>=0){if(l>=0&&r>=0)continue;int j=max(l,r);if(!R.locked[j][1])return 0;continue;}
            int L=c>=0?R.acrossLow[c][0]:R.lower[region(i)][0],H=c>=0?R.acrossHigh[c][0]:R.upper[region(i)][0];
            if(max(-L*w.curve[i],-H*w.curve[i])>0)return 0;
        }
        for(int i:w.possible){
            if(v[0]==2*(i+1)||v[1]==2*(i+1))continue;
            int l=owner(i),r=owner(i+1),d=w.d[i],e=w.d[i+1];if(l>=0&&r>=0)continue;Pos to=v;
            if(l>=0||r>=0){
                int j=l>=0?l:r,pinned=l>=0?i:i+1,pos=l>=0?i+1:i,mov=w.d[pos];
                int initialCount=src.prefix[initial[j]/2][mov];
                if(w.prefix[pinned][mov]!=initialCount)continue;
                int val=parity(7-mov-initialCount);
                if(R.locked[j][mov]||val<R.acrossLow[j][mov]||val>R.acrossHigh[j][mov])continue;
                if((l>=0?-1:1)*val*w.den[pos]<=0)continue;
                to[j]=2*pos+1;
            }else{
                int b=region(i);int hi=w.den[i]>0?R.upper[b][d]:-R.lower[b][d];
                int lo=w.den[i+1]>0?R.lower[b][e]:-R.upper[b][e];
                if(hi<lo||(hi==0&&lo==0))continue;
                if(d>R.k||e>R.k){
                    int f=d>R.k?i:i+1,mov=d>R.k?e:d;
                    int origin=src.loc[w.d[f]][w.ordinal[f]],cnt=src.prefix[origin][mov];
                    int val=parity(7-mov-cnt);
                    if(w.prefix[f][mov]!=cnt||val<R.lower[b][mov]||val>R.upper[b][mov])continue;
                }
            }
            int nn=w.neighbor[i];if(nn<knownCount)return 0;enqueue(nn,to);
        }
        for(int j=0;j<2;j++)if(kind[j]<0)for(int move:{-1,1}){
            int gap=v[j]/2,i=gap-(move<0);if(i<0||i>=28)continue;
            Pos to=v;to[j]+=2*move;
            if(to[0]>to[1]||owner(i)>=0)continue;
            int d=w.d[i],cnt=src.prefix[initial[j]/2][d],val=parity(7-d-cnt);
            if(w.prefix[gap][d]!=cnt||R.locked[j][d]||val<R.acrossLow[j][d]||val>R.acrossHigh[j][d]||val*w.den[i]*move>=0)continue;
            enqueue(n,to);
        }
        if((int)seen.size()>cap)return 0;
    }
    return seen.size();
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int> targets;load(cin,targets);ifstream f(argv[1]);string name;int degree,finite;vector<Shape> shapes;
    while(f>>name>>degree>>finite){
        Shape a;a.name=name;a.finite=finite;auto&r=a.r;r.blocks=true;r.k=degree;r.m=2;
        for(int j=0;j<3;j++)for(int d=0;d<7;d++)f>>r.lower[j][d]>>r.upper[j][d];
        for(int j=0;j<2;j++)for(int d=0;d<7;d++){int l,v;f>>l>>v;r.locked[j][d]=l;r.acrossLow[j][d]=r.acrossHigh[j][d]=v;}
        shapes.push_back(a);
    }
    int trials=stoi(argv[2]),offset=stoi(argv[3]),stride=stoi(argv[4]),cap=stoi(argv[5]);int seed=stoi(argv[6]);
    if(argc>7){string s;targets.clear();while(cin>>s)targets.push_back(id.at(s));}
    for(int u=offset;u<(int)targets.size();u+=stride){
        int w=targets[u];mt19937 gen(seed+u);shuffle(shapes.begin(),shapes.end(),gen);bool done=false;
        for(auto&a:shapes){
            array<vector<int>,2> pin;
            for(int j=0;j<2;j++)for(int i=0;i<28;i++)if(words[w].d[i]<=a.r.k&&a.r.locked[j][words[w].d[i]])pin[j].push_back(2*i+1);
            if(pin[0].empty()&&pin[1].empty())continue;
            for(int it=0;it<trials;it++){
                int j=pin[0].empty()?1:pin[1].empty()?0:gen()%2;array<int,2> v;
                v[j]=pin[j][gen()%pin[j].size()];int h=1-j;
                v[h]=!pin[h].empty()&&gen()%2 ? pin[h][gen()%pin[h].size()]:2*(gen()%29);
                if(v[0]>=v[1])continue;
                int cnt=mixed(w,a,v,cap);
                if(cnt){cout<<words[w].s<<" "<<a.name<<" 1 "<<cnt<<" "<<v[0]<<" "<<v[1]<<endl;done=true;break;}
            }
            if(done)break;
        }
    }
}
