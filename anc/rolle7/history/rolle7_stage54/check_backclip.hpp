struct Zone54 {std::array<std::array<std::pair<int,int>,5>,5> bound;};
std::vector<Zone54> zones;
void readZones(const char* root,const std::string& w){
    std::ifstream f(std::string(root)+".cells",std::ios::binary);
    if(!f)throw std::runtime_error("missing regions");
    std::string tail;for(char c:w)if(c>'0')tail.push_back(c);
    std::vector<int> labels;for(int i=0;i<(int)tail.size();i++)if(tail[i]=='2')labels.push_back(i);
    if(labels.size()!=5||tail.size()!=21)throw std::runtime_error("bad layout");
    for(;;){
        std::array<int32_t,420> row;
        f.read(reinterpret_cast<char*>(row.data()),sizeof(row));
        if(!f){if(!f.eof()||f.gcount()!=0)throw std::runtime_error("incomplete regions");break;}
        std::array<std::array<std::pair<int,int>,21>,21> ranges{};int k=0;
        for(int i=0;i<21;i++)for(int j=i+1;j<21;j++){
            int l=row[k++],h=row[k++];if(l<0||h<=0||l>h||h>65536)throw std::runtime_error("bad Q-gap");
            ranges[i][j]={l,h};
        }
        auto [l0,h0]=ranges[labels.front()][labels.back()];Zone54 z{};
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
            auto [l,h]=ranges[labels[i]][labels[j]];
            long long top=(long long)h*SC54;
            z.bound[i][j]={int((long long)l*SC54/h0),int(l0?std::min<long long>(SC54,top/l0+(top%l0!=0)):SC54)};
        }
        zones.push_back(z);
    }
}
bool zoneClip(std::array<int,5>& l,std::array<int,5>& h){
    std::array<int,5> minl=h,maxh=l;bool any=false;
    for(auto& zone:zones){
        auto x=l,y=h;bool good=true;
        for(int sweep=0;sweep<2&&good;sweep++)for(int i=0;i<5&&good;i++)for(int j=i+1;j<5;j++){
            auto [d,e]=zone.bound[i][j];
            if(x[i]+d>y[j]||y[i]+e<x[j]){good=false;break;}
            x[j]=std::max(x[j],x[i]+d);y[j]=std::min(y[j],y[i]+e);
            x[i]=std::max(x[i],x[j]-e);y[i]=std::min(y[i],y[j]-d);
        }
        if(good)for(int j=0;j<5;j++){any=true;minl[j]=std::min(minl[j],x[j]);maxh[j]=std::max(maxh[j],y[j]);}
    }
    if(any){l=minl;h=maxh;}return any;
}
