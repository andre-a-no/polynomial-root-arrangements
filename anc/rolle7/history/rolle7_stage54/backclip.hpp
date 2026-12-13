struct Zone54 {std::array<int,10> l,h;};
std::vector<Zone54> zones;
int pair54(int a,int b){return a*(41-a)/2+b-a-1;}
void readZones(const char* root,const std::string& w){
    std::ifstream in(std::string(root)+".cells",std::ios::binary);if(!in)throw std::runtime_error("missing cells");
    int q=0;std::vector<int> s;for(char c:w)if(c!='0'){if(c=='2')s.push_back(q);q++;}
    if(q!=21||s.size()!=5)throw std::runtime_error("wrong orientation");
    std::array<int32_t,420> c;
    while(in.read(reinterpret_cast<char*>(c.data()),sizeof(c))){
        int anchor=2*pair54(s.front(),s.back()),denL=c[anchor],denH=c[anchor+1];
        if(denH<=0)continue;Zone54 z;int t=0;
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
            int at=2*pair54(s[i],s[j]);
            z.l[t]=int(1LL*SC54*c[at]/denH);
            z.h[t]=int(denL?std::min<long long>(SC54,(1LL*SC54*c[at+1]+denL-1)/denL):SC54);t++;
        }
        zones.push_back(z);
    }
    if(!in.eof()||in.gcount())throw std::runtime_error("incomplete cell");
}
bool zoneClip(std::array<int,5>& lo,std::array<int,5>& hi){
    std::array<int,5> ml=hi,mh=lo;bool any=false;
    for(const Zone54& z:zones){
        auto l=lo,h=hi;bool good=true;
        for(int pass=0;pass<2&&good;pass++){
            int k=0;
            for(int i=0;i<5&&good;i++)for(int j=i+1;j<5;j++,k++){
                int d=z.l[k],e=z.h[k];
                if(h[j]-l[i]<d||l[j]-h[i]>e){good=false;break;}
                l[j]=std::max(l[j],l[i]+d);h[j]=std::min(h[j],h[i]+e);
                l[i]=std::max(l[i],l[j]-e);h[i]=std::min(h[i],h[j]-d);
            }
        }
        if(good){any=true;for(int i=0;i<5;i++){ml[i]=std::min(ml[i],l[i]);mh[i]=std::max(mh[i],h[i]);}}
    }
    if(any){lo=ml;hi=mh;}return any;
}
