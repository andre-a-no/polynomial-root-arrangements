from base54 import *
from partial54 import emit
from couple54 import shape,domains,inherit,halfspaces,save_rows,matrices,new_rows,data,both_shapes
import subprocess,numpy as np
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
def build(tmp,check=False):
    emit(tmp,check);f=tmp/('partialcheck.cpp' if check else 'partialgen.cpp');src=f.read_text()
    i=src.index('void replay(' if check else 'struct Solver{')
    src=src[:i]+(P/('check_levels54.hpp' if check else 'levels54.hpp')).read_text()+'\n'+src[i:]
    if check:
        k='    if(op==6||op==7){';end=src.index('    if(op==1)',src.index(k))
        src=src[:src.index(k)]+"""    if(op==6||op==9){
        std::array<int,9> p54{};if(op==9)for(int& x:p54)require(bool(f>>x),"missing convex comparison");
        if(l.empty)return;All L,H;auto gl=l.lo,gh=l.hi;
        bool ok=narrow(gl,gh,L,H)&&secularAudit(gl,gh,L,H);
        if(op==6){require(!ok,"false interval contradiction");return;}
        require(!ok||auditLevel(L,H,p54),"unproved level contradiction");return;
    }
"""+src[end:]
    else:
        src=src.replace('std::vector<std::array<int,6>> proof;','std::vector<std::array<int,10>> proof;').replace('++visited;','if(++visited>budget)return false;')
        a=src.index('if(k>=depth||hi[j]-lo[j]<=1){');b=src.index('        int m=',a)
        src=src[:a]+"""if(k%2==0){
            auto low=box.l,high=box.h;All L,H;Evidence54 e;
            if(!narrow(low,high,L,H)||!secularDiscovery(low,high,L,H)){proof.push_back({6});return true;}
            if(levelCut(L,H,e)){proof.push_back({9,e[0],e[1],e[2],e[3],e[4],e[5],e[6],e[7],e[8]});return true;}
        }
        if(k>=depth||hi[j]-lo[j]<=1)return false;
"""+src[b:]
        src=src.replace('r[0]==0?2:(r[0]==1||r[0]>=5)?0:', 'r[0]==9?9:r[0]==0?2:(r[0]==1||r[0]>=5)?0:')
    out=tmp/('levelC.cpp' if check else 'levelS.cpp');out.write_text(src);exe=out.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17','-I',S49,out,'-o',exe],check=True);return exe
def job(args):
    w,buf,sb,rev=args;A,E=matrices(w);_,raw,_=json.loads(gzip.decompress(buf));A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0)
    t,q,p,flip=key(w,rev);out=W/'levels'
    with TemporaryDirectory(dir=out)as d:
        sub=Path(d);lin=sub/'rows';save_rows(w,flip,A,E,Path(str(lin)+'.x'));f=sub/'input';c=sub/'cuts';pr=sub/'proof';cs=halfspaces(sb,flip)
        f.write_text(f'{t} {q} {p}\n');c.write_text(f'{t} {q} {p} {len(cs)}\n'+''.join(' '.join(map(str,r))+'\n' for r in cs))
        subprocess.run([W/'levelS',f,pr,'11000','53',c,lin,sub/'unused'],check=True)
        if pr.stat().st_size:
            (out/(w+'.tree.gz')).write_bytes(gzip.compress(pr.read_bytes(),mtime=0));(out/(w+'.json')).write_text(json.dumps({'word':w,'reverse':rev}))
def run():
    build(W);inherit();ds=data();sb=both_shapes();ws=ordered('levels54')[:int(sys.argv[1])];d=W/'levels';d.mkdir(exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,_ in enumerate(pool.map(job,((w,ds[w],sb[w],int(w[-8:],7)%2==0) for w in ws),chunksize=1)):
            if (i+1)%100==0:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
