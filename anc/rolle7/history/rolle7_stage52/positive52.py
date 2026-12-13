from base52 import *
import subprocess,random
from concurrent.futures import ThreadPoolExecutor
from prev_certify_new import bracket_certificate
from controls import verify
from positive_checks import check_all
def build():
    s=(S49/'smooth49.cpp').read_text();i=s.index('struct Target{');j=s.index('    bool solve(Vec gaps',i)
    body="""
struct Target{
    std::array<int,28> seq{};
    Target(const std::string& w){
        std::array<int,7> used{};int n=0;
        for(char c:w){int d=c-'0';seq[n++]=d*(15-d)/2+used[d]++;}
    }
    Inequalities evaluate(const Vec& logg,std::array<Num,7>& roots)const{
        Inequalities answer;std::array<Value,28> nodes;
        Vec widths{};Num z=*std::max_element(logg.begin(),logg.end()),total=0;
        for(int i=0;i<6;i++){widths[i]=std::exp(logg[i]-z);total+=widths[i];}
        for(double& h:widths)h/=total;
        for(int i=0;i<7;i++){
            if(i)nodes[i].y=nodes[i-1].y+widths[i-1];if(i==6)nodes[i].y=1;roots[i]=nodes[i].y;
            for(int j=0;j<6;j++)nodes[i].grad[j]=widths[j]*((j<i?1.:0.)-nodes[i].y);
        }
        for(int d=0;d<6;d++){
            int n=7-d,off=d*(15-d)/2;Num x[7];for(int j=0;j<n;j++)x[j]=nodes[off+j].y;
            for(int k=0;k<n-1;k++){
                auto& v=nodes[off+n+k];v.y=critical(x,n,k);
                Num wt[7],sum=0;for(int j=0;j<n;j++){
                    Num t=v.y-x[j];if(t==0){answer.feasible=false;answer.merit=-1e30;return answer;}
                    wt[j]=1/(t*t);sum+=wt[j];}
                for(int j=0;j<n;j++)for(int h=0;h<6;h++)v.grad[h]+=wt[j]/sum*nodes[off+j].grad[h];
            }
        }
        for(int i=1;i<28;i++)answer.add(difference(nodes[seq[i]],nodes[seq[i-1]]));
        return answer;
    }
"""
    main=s.index('#ifndef',j) if '#ifndef' in s[j:] else s.index('int main(',j)
    tail=s[j:main].replace('std::array<Num,6>','std::array<Num,7>').replace('double H[5][6]','double H[6][7]').replace('[5]','[6]').replace('<5','<6').replace('<=5','<=6').replace('iter<65','iter<65')
    head=s[:i].replace('std::array<Num,5>','std::array<Num,6>').replace('k<5','k<6')
    code=head+body+tail+"""
int main(int argc,char**argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string w;
    while(in>>w){std::array<double,7> r;for(double &a:r)in>>a;Vec logg;
        for(int i=0;i<6;i++)logg[i]=std::log(std::max(1e-17,r[i+1]-r[i]));
        Target target(w);if(!target.solve(logg,r))continue;
        out<<w;for(double x:r)out<<" "<<std::llround(x*1e15);out<<std::endl;}
}
"""
    (P/'positive.cpp').write_text(code);subprocess.run(['g++','-O3','-std=c++17',P/'positive.cpp','-o',P/'positive'],check=True)
if __name__=='__main__':
    build();ws=set(words());rows={w:[] for w in ws}
    for path in sorted((S49/'numeric').glob('start*.txt.gz')):
        for line in lines(path):
            w,dist,src,*r=line.split()
            if w in ws and len(r)==7:rows[w].append((int(dist),src,r))
    chosen=[]
    for w in sorted(ws):
        for d,src,r in sorted(rows[w])[:2]:chosen.append(' '.join([w,*r]))
    out=P/'numerical';out.mkdir(exist_ok=True)
    def job(j):
        f=out/f'{j}.in';f.write_text(''.join(s+'\n' for s in chosen[j::3]));subprocess.run([P/'positive',f,f.with_suffix('.hits')],check=True)
    with ThreadPoolExecutor(3)as pool:list(pool.map(job,range(3)))
    hits={};raw=0
    for f in out.glob('*.hits'):
        for line in f.read_text().splitlines():
            raw+=1;w,*r=line.split();rr=list(map(int,r));poly=[1]
            for a in rr:poly=[v-a*b for v,b in zip(poly+[0],[0]+poly)]
            ans=bracket_certificate(poly,rr[-1],60)
            if ans and ans[0]==w:hits[w]=ans[1]
    rec=[{'word':w,'certificate':c} for w,c in sorted(hits.items())];check_all(rec)
    (P/'positive.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for r in rec))
    (P/'positive_stats.json').write_text(json.dumps({'starts':len(chosen),'raw':raw,'accepted':len(rec)})+'\n')
