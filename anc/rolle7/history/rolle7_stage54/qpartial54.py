from base54 import *
import subprocess
def emit(tmp,check=False):
    s=(S52/('replay_cross.cpp' if check else 'cross_chart.cpp')).read_text()
    i=s.index('std::vector<std::array<long long,5>>')
    s=s[:i]+'std::ofstream qRegion;\n'+s[i:]
    if check:
        s=s.replace('readShape(argv[9]);','qRegion.open(std::string(argv[9])+".raw",std::ios::binary|std::ios::app);readShape(argv[9]);')
        old='for(int id:survivors)reached[id]=true;return;';assert old in s
        s=s.replace(old,"""std::array<int32_t,420> a;int n=0;
        for(int i=0;i<21;i++)for(int j=i+1;j<21;j++){
            int l=std::max(0,low[j]-high[i]),h=high[j]-low[i];
            for(int k=0;k<6;k++){l=std::max(l,diff[k][j].first-diff[k][i].second);h=std::min(h,diff[k][j].second-diff[k][i].first);}
            if(h<=0||l>h)return;a[n++]=l;a[n++]=h;
        }
        qRegion.write(reinterpret_cast<const char*>(a.data()),sizeof(a));if(!qRegion)throw std::runtime_error("q cover");return;""")
    else:
        s=s.replace('readShape(argv[10]);','qRegion.open(std::string(argv[10])+".raw",std::ios::binary|std::ios::app);readShape(argv[10]);')
        a=s.index('#ifdef RECORD_SEEDS');b=s.index('            return;',a)
        s=s[:a]+"""            std::array<int32_t,420> out;int n=0;
            for(int i=0;i<21;i++)for(int j=i+1;j<21;j++){
                int a=std::max(0,l[j]-u[i]),b=u[j]-l[i];
                for(auto& d:rel){a=std::max(a,d[j].lo-d[i].hi);b=std::min(b,d[j].hi-d[i].lo);}
                if(a>b||b<=0)return;out[n++]=a;out[n++]=b;
            }
            qRegion.write(reinterpret_cast<const char*>(out.data()),sizeof(out));if(!qRegion)throw std::runtime_error("q cover");
"""+s[b:]
        s=s.replace('nodes>=3000','false')
    f=tmp/('qpartcheck.cpp' if check else 'qpart.cpp');f.write_text(s);exe=f.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17',f,'-o',exe],check=True);return exe
