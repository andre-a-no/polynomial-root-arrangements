#define MULTI_NO_MAIN
#include "multi.cpp"
struct Pinned{int i,d,p;};
int pinpath(int start,const vector<Pinned>&pins,int g,int cap){
    const int m=pins.size();int k=0,zeros=0;Points src{};vector<int> ex,rest;
    for(int j=0;j<m;j++){auto a=pins[j];k+=a.p;ex.push_back(a.p);rest.push_back(a.p-(a.d==0));zeros+=(a.d==0);src[j]=a.i;}
    int n=7-zeros;if(n<2 || (k==7&&g<0))return 0;
    Direction R(ex,g);int far=7-k;bool finite=far>=3||(far==2&&g>0);int right=k-zeros;
    array<int,8>expected{},actual{};
    if(far==2){expected[0]++;expected[m]++;}if(far==1)expected[g>0?0:m]++;
    for(int loc=0;loc<28;loc++)if(words[start].d[loc]==0&&!binary_search(src.begin(),src.begin()+m,loc))actual[upper_bound(src.begin(),src.begin()+m,loc)-src.begin()]++;
    bool allLocked=true;
    for(int j=0;j<m;j++){
        right-=rest[j];int loc=src[j],past=0;for(int u=j+1;u<m;u++)past+=(pins[u].d==0);
        int qsign=parity(words[start].zeros[loc]-past);
        if(pins[j].d==0&&rest[j]==0){allLocked=false;continue;}
        int sign=-g*qsign*parity(right);
        finite|=rest[j]>=3||(rest[j]==2&&sign<0);
        if(rest[j]==2){expected[j]++;expected[j+1]++;}
        else if(rest[j]==1)expected[j+(sign>0)]++;
    }
    if(!finite && allLocked && expected!=actual)finite=true;
    if(!finite)return 0;
    vector<pair<int,Points>> queue{{start,src}};unordered_set<uint64_t>seen{key(start,src,m)};
    for(size_t h=0;h<queue.size();h++){
        auto [idx,a]=queue[h];auto&w=words[idx];array<int,28> owner{},slot{};owner.fill(-1);int b=0;
        for(int i=0;i<28;i++){slot[i]=b;if(b<m&&a[b]==i)owner[i]=b++;}
        auto add=[&](int w,const Points&t){if(seen.insert(key(w,t,m)).second)queue.emplace_back(w,t);};
        for(int i:w.terminal){
            int l=owner[i],r=owner[i+2];if(owner[i+1]>=0 || (l>=0&&r>=0))continue;
            if(l<0&&r<0){
                if(-R.lower[slot[i]][0]*w.curve[i]>0)return 0;
            }else{
                int j=l>=0?l:r;if(rest[j]!=0)continue;int fRight=0,sRight=0;
                for(int u=j+1;u<m;u++){fRight+=pins[u].d==0;sRight+=rest[u];}
                int move=l>=0?i+2:i;
                int qright=w.zeros[move]-fRight-(l<0);
                int velocity=-g*parity(sRight+qright);
                if((l>=0&&velocity<0)||(r>=0&&velocity>0)){Points t=a;t[j]=move;add(idx,t);}
            }
        }
        for(int i:w.possible){
            int l=owner[i],r=owner[i+1];if(l>=0&&r>=0)continue;
            int d=w.d[i],e=w.d[i+1];Points t=a;
            if(l>=0||r>=0){
                int j=l>=0?l:r,digit=l>=0?e:d,pos=l>=0?i+1:i;
                if(digit<pins[j].p || digit>k)continue;
                int count=words[start].prefix[src[j]][digit];
                if(w.prefix[a[j]][digit]!=count)continue;
                int val=parity(7-digit-count);
                if(val<R.acrossLow[j][digit]||val>R.acrossHigh[j][digit])continue;
                if((l>=0? -1:1)*val*w.den[pos]<=0)continue;
                t[j]=pos;
            }else{
                int reg=slot[i];int hi=w.den[i]>0?R.upper[reg][d]:-R.lower[reg][d];
                int lo=w.den[i+1]>0?R.lower[reg][e]:-R.upper[reg][e];
                if(hi<lo||(hi==0&&lo==0))continue;
                if(d>k||e>k){
                    int f=d>k?i:i+1,v=d>k?e:d;
                    int origin=words[start].loc[w.d[f]][w.ordinal[f]],cnt=words[start].prefix[origin][v];
                    if(w.prefix[f][v]!=cnt)continue;
                    int val=parity(7-v-cnt);if(val<R.lower[reg][v]||val>R.upper[reg][v])continue;
                }
            }
            int v=w.neighbor[i];if(v<knownCount)return 0;add(v,t);
        }
        if((int)seen.size()>cap)return 0;
    }
    return seen.size();
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);vector<int> targets;load(cin,targets);
    int h=stoi(argv[1]),stride=stoi(argv[2]),seed=stoi(argv[3]),cap=stoi(argv[4]);
    if(argc>5){targets.clear();string s;while(cin>>s)targets.push_back(id.at(s));}
    for(int t=h;t<(int)targets.size();t+=stride){
        int w=targets[t];vector<vector<Pinned>> opts;vector<Pinned> now;
        auto fill=[&](auto&self,int pos,int budget)->void{
            if(!now.empty())opts.push_back(now);
            for(int j=pos;j<28;j++)for(int p=words[w].d[j]+1;p<=budget;p++){
                now.push_back({j,words[w].d[j],p});self(self,j+1,budget-p);now.pop_back();
            }
        };fill(fill,0,7);mt19937 gen(seed+t);shuffle(opts.begin(),opts.end(),gen);
        bool done=false;for(auto&sel:opts){for(int g:{1,-1}){
            int n=pinpath(w,sel,g,cap);
            if(n){cout<<words[w].s<<" "<<g<<" "<<n;for(auto a:sel)cout<<" "<<a.i<<" "<<a.p;cout<<endl;done=true;break;}
        }if(done)break;}
    }
}
