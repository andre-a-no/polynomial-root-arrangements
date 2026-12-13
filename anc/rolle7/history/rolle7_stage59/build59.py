"""Build the search from the archived stage-58 graph kernel plus stage-59 exit tests."""
import subprocess
from pathlib import Path

def build(parent,dest,through=False):
    dest.mkdir(exist_ok=True,parents=True)
    src=parent/'multi.cpp'
    s=src.read_text()
    s=s.replace('bool blocks=false,drop=false','bool blocks=false,drop=false,cluster=false')
    pos=s.index('enum {escape')
    s=s[:pos]+'unordered_set<string> sextics;\n'+s[pos:]
    old='if((w.s.compare(0,7,"0123456")==0 && a[0]>=7)||(w.s.compare(21,7,"6543210")==0 && a[R.m-1]<=21))return escape;'
    new='if((w.s.compare(0,7,"0123456")==0 && a[0]>=7 && sextics.count(w.s.substr(7)))||(w.s.compare(21,7,"6543210")==0 && a[R.m-1]<=21 && sextics.count(w.s.substr(0,21))))return escape;'
    assert s.count(old)==1;s=s.replace(old,new)
    old='}else if(!bounded){'
    new="""}else if(R.cluster){
            bool valid=true;
            for(int j=0;j<R.m && valid;++j){
                int lo=a[j],hi=a[j];
                auto possible=[&](int i){int d=w.d[i];return d<=R.k && R.acrossLow[j][d]<=0 && R.acrossHigh[j][d]>=0;};
                while(lo>0 && possible(lo-1))--lo;
                while(hi<28 && possible(hi))++hi;
                for(int d=0;d<=min(6,R.k);d++){
                    int need=0;
                    while(d+need<=min(R.k,6) && R.locked[j][d+need])++need;
                    if(w.prefix[hi][d]-w.prefix[lo][d]<need)valid=false;
                }
            }
            if(valid)return escape;
        }else if(!bounded){"""
    assert s.count(old)==1;s=s.replace(old,new)
    if through:
        # All available words can be internal vertices, including certified examples.
        s=s.replace('for(int i=n;i<(int)words.size();i++){','for(int i=0;i<(int)words.size();i++){')
        s=s.replace('if(v<knownCount)return escape;enqueue(v,a);','enqueue(v,a);')
    (dest/'multi.cpp').write_text(s)
    (dest/'partition.cpp').write_bytes((parent/'partition.cpp').read_bytes())
    subprocess.run(['g++','-std=c++17','-O3','-I',dest,Path(__file__).with_name('seek59.cpp'),'-o',dest/'seek59'],check=True)

if __name__=='__main__':
    import sys
    build(*map(Path,sys.argv[1:3]),'--through' in sys.argv)
