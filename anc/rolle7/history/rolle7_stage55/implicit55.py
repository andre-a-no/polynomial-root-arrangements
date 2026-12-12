from base55 import *
import subprocess
def build(tmp,check=False):
    s=(S50/('replay_chart.cpp' if check else 'chart50.cpp')).read_text();i=s.index('void replay(' if check else 'struct Solver{')
    s=s[:i]+('#define VERIFY55\n' if check else '')+(P/'implicit55.hpp').read_text()+'\n'+s[i:]
    if check:
        k='    if(op==1){';s=s.replace(k,'''    if(op==11){if(l.empty)return;Oracle55 oracle(l.lo,l.hi,p.qm,p.pm,p.anchor);
        require(oracle.solve(oracle.initialL,oracle.initialH,nullptr,nullptr,2),"uncertified integral-level contradiction");return;}
'''+k)
    else:
        k='        int j=0;';i=s.index(k,s.index('struct Solver{'))
        s=s[:i]+'''        if(k>=8 && k%4==0){Oracle55 oracle(box.l,box.h,s.qmask,s.pmask,s.anchor);
            if(oracle.solve(oracle.initialL,oracle.initialH,nullptr,nullptr,2)){proof.push_back({11});return true;}}
'''+s[i:];s=s.replace('(r[0]==1||r[0]==5)?0:', '(r[0]==1||r[0]==5||r[0]==11)?0:')
    out=tmp/('implicitcheck.cpp' if check else 'implicit.cpp');out.write_text(s);exe=out.with_suffix('')
    subprocess.run(['g++','-std=c++17','-O3','-I',S49,out,'-o',exe],check=True)
    return exe
