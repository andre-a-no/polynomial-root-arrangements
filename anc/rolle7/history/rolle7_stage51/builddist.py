from base51 import *
import subprocess
def files():
    for check in [False,True]:
        s=(S50/('replay_chart.cpp' if check else 'chart50.cpp')).read_text()
        point='struct LeafCheck{' if check else 'struct Box{'
        s=s.replace(point,'''using DistKey=std::tuple<std::string,unsigned,unsigned>;
using DistRow=std::array<int,4>;
std::map<DistKey,std::vector<DistRow>> bound_table;
const std::vector<DistRow>* activeD;
void read_dist(const char* path){
    std::ifstream fi(path);std::string t;unsigned q,p;int num;
    while(fi>>t>>q>>p>>num){
        auto& dst=bound_table[{t,q,p}];
        for(int i=0;i<num;i++){DistRow r;if(!(fi>>r[0]>>r[1]>>r[2]>>r[3]))throw std::runtime_error("distance input");dst.push_back(r);}
    }
}
'''+point)
        if not check:
            marker='    }\n    Interval delta(int a,int b)const'
            s=s.replace(marker,'''        // Constraints apply also after translating every marker by the same anchor.
        auto restrict=[&](auto& L,auto& H){
            for(int pass=0;pass<4;pass++){
                for(auto row:*activeD){
                    auto [a,b,u,v]=row;
                    L[b]=std::max(L[b],L[a]+u);H[b]=std::min(H[b],H[a]+v);
                    L[a]=std::max(L[a],L[b]-v);H[a]=std::min(H[a],H[b]-u);
                    if(L[a]>H[a]||L[b]>H[b]){empty=true;return;}
                }
                for(int i=1;i<15;i++)L[i]=std::max(L[i],L[i-1]);
                for(int i=13;i>=0;i--)H[i]=std::min(H[i],H[i+1]);
                for(int i=0;i<15;i++)if(L[i]>H[i]||(i&&L[i-1]>=H[i])){empty=true;return;}
            }
        };
        restrict(l,h);if(empty)return;
        for(int k=0;k<5;k++){
            std::array<int,15> a,b;
            for(int i=0;i<15;i++){a[i]=dist[k][i].first;b[i]=dist[k][i].second;}
            restrict(a,b);if(empty)return;
            for(int i=0;i<15;i++)dist[k][i]={a[i],b[i]};
        }
'''+marker)
            s=s.replace('readRows(argv[5]);','read_dist(argv[6]);readRows(argv[5]);').replace('activeRows=&restrictions.at({t,q,p});','activeRows=&restrictions.at({t,q,p});activeD=&bound_table.at({t,q,p});')
        else:
            marker='    }\n    IntervalB diff(int i,int j)const'
            s=s.replace(marker,'''        // Difference constraints are edges whose path lengths give upper bounds.
        // Four sweeps use the source row order for identical leaf enclosures.
        auto closure=[&](auto& lower,auto& upper){
            auto edges=[&](int a,int b,int d){upper[b]=std::min(upper[b],upper[a]+d);lower[a]=std::max(lower[a],lower[b]-d);};
            for(int round=0;round<4;round++){
                auto l0=lower,h0=upper;
                for(const auto& row:*activeD){auto [a,b,l,h]=row;lower[b]=std::max(lower[b],lower[a]+l);upper[b]=std::min(upper[b],upper[a]+h);edges(b,a,-l);edges(a,b,h);if(lower[a]>upper[a]||lower[b]>upper[b]){empty=true;return;}}
                for(int i=0;i<14;i++)lower[i+1]=std::max(lower[i+1],lower[i]);
                for(int i=14;i>0;i--)upper[i-1]=std::min(upper[i-1],upper[i]);
                for(int j=0;j<15;j++)if(lower[j]>upper[j]||(j<14&&lower[j]>=upper[j+1])){empty=true;return;}
                if(lower==l0&&upper==h0)return;
            }
        };
        closure(lo,hi);if(empty)return;
        for(auto& d:rel){std::array<int,15>L,H;for(int j=0;j<15;j++){L[j]=d[j].first;H[j]=d[j].second;}
            closure(L,H);if(empty)return;for(int j=0;j<15;j++)d[j]={L[j],H[j]};}
'''+marker)
            s=s.replace('readRows(argv[3]);','read_dist(argv[4]);readRows(argv[3]);').replace('activeRows=&restrictions.at({t,(unsigned)q,(unsigned)p});','activeRows=&restrictions.at({t,(unsigned)q,(unsigned)p});activeD=&bound_table.at({t,(unsigned)q,(unsigned)p});')
        name='replay_dist' if check else 'dist_chart';(P/(name+'.cpp')).write_text(s)
        subprocess.run(['g++','-O3','-std=c++17','-I',str(S49),str(P/(name+'.cpp')),'-o',str(P/name)],check=True)
if __name__=='__main__':files()
