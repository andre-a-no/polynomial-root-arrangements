"""Generate and independently verify partial covers in the second-derivative chart."""
from base54 import *
import subprocess
def emit(tmp,check=False):
    a=(S53/('audit.hpp' if check else 'contract.hpp')).read_text()
    b=(S53/('check_secular.hpp' if check else 'secular.hpp')).read_text()
    if check:
        a=a.replace("arrangement[j]!='0'","arrangement[j]>'1'").replace('used!=21','used!=15').replace('-65536/4','-65536/2').replace('65536*5/4','65536*3/2')
        b=b.replace("arrangement[i]!='0'","arrangement[i]>'1'")
    else:
        a=a.replace("fullWord[i]=='0'","fullWord[i]<='1'").replace("fullWord[i]!='0'","fullWord[i]>'1'").replace('-16384','-32768').replace('81920','98304')
        b=b.replace("fullWord[i]!='0'","fullWord[i]>'1'")
    word='arrangement' if check else 'fullWord'
    helper=(P/'encode54.hpp').read_text().replace('CURRENT_WORD',word)
    if not check:
        src=(S50/'chart50.cpp').read_text();i=src.index('struct Solver{')
        src=src[:i]+a+'\n'+b+'\n'+helper+'\n'+src[i:]
        src=src.replace('if(++visited>budget)return false;','++visited;')
        stop='if(k>=depth||hi[j]-lo[j]<=1)return false;'
        assert stop in src
        src=src.replace(stop,"""if(k>=depth||hi[j]-lo[j]<=1){
            auto fixedLow=box.l,fixedHigh=box.h;All L,H;
            if(!narrow(fixedLow,fixedHigh,L,H)||!secularDiscovery(fixedLow,fixedHigh,L,H)){proof.push_back({6});return true;}
            proof.push_back({7});emitCell(L,H,box.dist);return true;
        }""")
        src=src.replace('readRows(argv[5]);','loadFull(argv[6]);regionOutput.open(argv[7],std::ios::binary);readRows(argv[5]);')
        src=src.replace('(r[0]==1||r[0]==5)?0:', '(r[0]==1||r[0]>=5)?0:')
    else:
        src=(S50/'replay_chart.cpp').read_text();i=src.index('void replay(');src=src[:i]+a+'\n'+b+'\n'+helper+'\n'+src[i:]
        token='    if(op==1){require(l.empty,'
        assert token in src
        src=src.replace(token,"""    if(op==6||op==7){
        if(l.empty)return;
        auto fixedLow=l.lo,fixedHigh=l.hi;All L,H;
        bool nonempty=narrow(fixedLow,fixedHigh,L,H)&&secularAudit(fixedLow,fixedHigh,L,H);
        if(op==6){require(!nonempty,"false full-word pruning");return;}
        if(nonempty)emitCell(L,H,l.rel);return;
    }
"""+token)
        src=src.replace('readRows(argv[3]);','loadFull(argv[4]);regionOutput.open(argv[5],std::ios::binary);readRows(argv[3]);')
    f=tmp/('partialcheck.cpp' if check else 'partialgen.cpp');f.write_text(src);exe=f.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17','-I',S49,f,'-o',exe],check=True)
    return exe
if __name__=='__main__':emit(W,'check' in sys.argv)
