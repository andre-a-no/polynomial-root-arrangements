from base54 import *
from heights_exact import get_cert
from positive_checks import check_all
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import subprocess,math,random
def build(tmp):
    s=(S49/'smooth49.cpp').read_text();p=s.index('    bool solve(Vec gaps,');q=s.index('\n};',p)
    s=s[:p]+r"""
    bool solve(Vec g,std::array<Num,6>& roots)const{
        double radius=1.5;
        auto penalty=[](const Inequalities& a){
            if(a.merit<-1e20)return 1e100;
            double ss=0;for(int i=0;i<a.n;i++){double z=std::min(0.,a.rows[i].y);ss+=z*z;}
            return ss+2*std::pow(std::min(0.,a.merit),2);
        };
        for(int it=0;it<65;it++){
            auto a=evaluate(g,roots);if(a.feasible)return true;if(a.merit<-1e20)return false;
            Vec step{};double target=std::clamp(-a.merit*.015,1e-10,.004);
            for(int cycle=0;cycle<60;cycle++){
                int k=-1;double gap=0;
                for(int i=0;i<a.n;i++){double z=target-a.rows[i].y;
                    for(int j=0;j<5;j++)z-=a.rows[i].grad[j]*step[j];if(z>gap){k=i;gap=z;}
                }
                if(k<0||gap<target*.005)break;
                for(int j=0;j<5;j++)step[j]+=gap*a.rows[k].grad[j];
            }
            double m=0;for(double v:step)m=std::max(m,std::abs(v));if(m<1e-13)break;
            double rate=std::min(1.,radius/m),best=penalty(a);Vec accepted=g;bool changed=false;
            for(int b=0;b<8;b++,rate*=.5){
                Vec next=g;for(int k=0;k<5;k++)next[k]+=rate*step[k];
                auto r=evaluate(next,roots);if(r.feasible)return true;double f=penalty(r);
                if(f<best*(1.-1e-9)){accepted=next;best=f;changed=true;break;}
            }
            if(changed){g=accepted;radius=std::min(3.,radius*1.25);}
            else{radius*=.25;if(radius<1e-6)break;}
        }return false;
    }
"""+s[q:];f=tmp/'witness.cpp';f.write_text(s);exe=f.with_suffix('')
    subprocess.run(['g++','-O3','-std=c++17',f,'-o',exe],check=True);return exe
def run():
    mode=sys.argv[1];ws=set(words());starts=[];rng=random.Random(541904)
    if mode=='catalog':
        cached={w:[] for w in ws}
        for pattern in ['start*.txt.gz','center*.txt.gz']:
            for f in sorted((S49/'numeric').glob(pattern)):
                for line in lines(f):
                    t=line.split()
                    if len(t)==10 and t[0] in ws:cached[t[0]].append(t)
        for w,vals in sorted(cached.items()):
            for x in sorted(vals,key=lambda t:(int(t[1]),t[2:]))[:3]:starts.append(' '.join(x))
    else:
        for w,points in map(json.loads,lines(W/'adaptive/seeds.gz')):
            for roots in points:
                if any(b<=a for a,b in zip(roots,roots[1:])):continue
                for shift in (0,.30,-.85):
                    lengths=[(b-a)*math.exp(shift*rng.uniform(-1,1)) for a,b in zip(roots,roots[1:])]
                    r=[0];total=sum(lengths)
                    for x in lengths:r.append(r[-1]+x/total)
                    r[-1]=1;starts.append(' '.join(map(str,[w,0,'local',*r,0])))
    out=W/('positive_'+mode);out.mkdir(exist_ok=True);binary=build(out);workers=int(sys.argv[2])
    def job(j):
        f=out/f'{j}.input';o=f.with_suffix('.hits');f.write_text('\n'.join(starts[j::workers])+'\n')
        subprocess.run([binary,f,o],check=True,stderr=subprocess.DEVNULL);return o.read_text().splitlines()
    with ThreadPoolExecutor(workers)as pool:res=sum(pool.map(job,range(workers)),[])
    pos={}
    for l in res:
        w,*z=l.split();cert=get_cert(w,list(map(int,z)))
        if cert:pos[w]=cert
    rr=[{'word':w,'certificate':c} for w,c in sorted(pos.items())];assert check_all(rr)==len(rr)
    (out/'stats.json').write_text(json.dumps({'targets':len({s.split()[0] for s in starts}),'starts':len(starts),'raw':len(res),'witnesses':rr}))
if __name__=='__main__':run()
