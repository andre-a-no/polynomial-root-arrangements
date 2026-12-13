from base53 import *
import subprocess
def emit(tmp,check=False,secular=False,fiber=False):
    file=S52/('replay_cross.cpp' if check else 'cross_chart.cpp')
    s=file.read_text();i=s.index('std::vector<std::array<long long,5>>')
    s=s[:i]+('#include "audit.hpp"\n' if check else '#include "contract.hpp"\n')+s[i:]
    s=s.replace('readShape(argv[9]);','loadFull(argv[9]);readShape(argv[9]);') if check else s.replace('readShape(argv[10]);','loadFull(argv[10]);readShape(argv[10]);')
    if check:
        key='        if(shapeReject(tail,low,high))return;'
        s=s.replace(key,key+"""
        if(level%3==0){
            All fullLow,fullHigh;
            if(!narrow(low,high,fullLow,fullHigh))return;
            if(level>=6&&levelImpossible(x,y,fullLow,fullHigh))return;
        }
""")
    else:
        key='        if(shapeReject(tail,l,u))return;'
        s=s.replace(key,key+"""
        if(level%3==0){
            All fullLow,fullHigh;
            if(!narrow(l,u,fullLow,fullHigh))return;
            if(level>=6&&levelImpossible<__int128_t>(L,H,fullLow,fullHigh))return;
        }
""").replace('nodes>=3000','nodes>=3800')
    if secular or fiber:
        anchor='std::vector<std::array<long long,5>>'
        ix=s.index(anchor);s=s[:ix]+('#include "check_secular.hpp"\n' if check else '#include "secular.hpp"\n')+s[ix:]
        token='if(!narrow(low,high,fullLow,fullHigh))return;' if check else 'if(!narrow(l,u,fullLow,fullHigh))return;'
        s=s.replace(token,token+('if(!secularAudit(low,high,fullLow,fullHigh))return;' if check else 'if(!secularDiscovery(l,u,fullLow,fullHigh))return;'))
    if fiber:
        ix=s.index('std::vector<std::array<long long,5>>')
        s=s[:ix]+('#include "check_fiber.hpp"\n' if check else '#include "fiber.hpp"\n')+s[ix:]
        token='if(!secularAudit(low,high,fullLow,fullHigh))return;' if check else 'if(!secularDiscovery(l,u,fullLow,fullHigh))return;'
        op='fiberAudit' if check else 'fiberContract';s=s.replace(token,token+'if(level>=6&&level%6==0){if(!'+op+'(fullLow,fullHigh))return;'+token+'}')
    name=('check' if check else '')+('fiber_bin' if fiber else 'secular' if secular else 'full')
    cpp=tmp/(name+'.cpp');cpp.write_text(s)
    exe=cpp.with_suffix('');extra=['-lgmpxx','-lgmp'] if check else []
    subprocess.run(['g++','-O3','-std=c++17','-I',P,cpp,*extra,'-o',exe],check=True)
    return exe
if __name__=='__main__':emit(P.parent/'work53','check' in sys.argv,'secular' in sys.argv,'fiber' in sys.argv)
