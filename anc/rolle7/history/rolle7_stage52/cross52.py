from base52 import *
from regional52 import inherit
from scan52 import load_bounds
from cover49 import domains,signature
from shape_bounds50 import vectors
from verify49 import supported
from verify_lp49 import dirs
from concurrent.futures import ThreadPoolExecutor
import numpy as np,subprocess,csv
def build():
    common="""
std::vector<std::array<long long,5>> extraShape;
void readShape(const char* root){
    std::ifstream fi(std::string(root)+".s");std::array<long long,5> row;
    while(fi>>row[0]>>row[1]>>row[2]>>row[3]>>row[4])extraShape.push_back(row);
}
template<class Range> bool shapeReject(const std::string& tail,const Range& low,const Range& high){
    std::array<int,5> idx;int n=0;for(int i=0;i<21;i++)if(tail[i]=='1')idx[n++]=i;
    for(const auto& row:extraShape){long long mx=0;for(int k=0;k<5;k++)mx+=row[k]*(row[k]>0?high[idx[k]]:low[idx[k]]);
        if(mx<0)return true;}return false;
}
"""
    s=(S50/'mixed50.cpp').read_text();i=s.index('using I =');s=(s[:i]+common+s[i:]).replace('nodes>=75000','nodes>=3000');s=s.replace('        Relative rel;','        if(shapeReject(tail,l,u))return;\n        Relative rel;').replace('if(argc==11){std::ifstream','if(argc==11){readShape(argv[10]);std::ifstream')
    r=(S50/'mixed_check50.cpp').read_text();j=r.index('using Exact');r=r[:j]+common+r[j:]
    r=r.replace('        std::array<Ranges,6> diff;','        if(shapeReject(tail,low,high))return;\n        std::array<Ranges,6> diff;').replace('std::ifstream file(argv[9]);','readShape(argv[9]);std::ifstream file(argv[9]);')
    for name,src in [('cross_chart',s),('replay_cross',r)]:
        (P/(name+'.cpp')).write_text(src);subprocess.run(['g++','-O3','-std=c++17',P/(name+'.cpp'),'-o',P/name],check=True)
def shape_coeff(b,flip):
    out=[]
    for d,k in zip(vectors(),b):
        if k<=min(d)*65536:continue
        if flip:d=d[::-1]
        z=[k-d[0]*65536,*[65536*(d[i]-d[i+1]) for i in range(3)],d[3]*65536-k];g=np.gcd.reduce(np.abs(z));out.append(tuple(v//int(g) for v in z))
    return sorted(set(out))
def run():
    build();base=words();reg=load_bounds(True);mixed={}
    with gzip.open(S50/'runs/mixed.multipliers.jsonl.gz','rt')as f:
        for w,proof in map(json.loads,f):
            b=[min(d)*65536 for d in dirs()]
            for i,k,*_ in proof:b[i]=k
            mixed[w]=b
    with (S51/'results/derivative_families.tsv').open()as f:fam={r['tail'] for r in csv.DictReader(f,delimiter='\t') if r['status51']=='unresolved'}
    ws=sorted(set(base)&set(mixed),key=lambda w:(not any(signature(z)[0] in fam for z in [w,w[::-1]]),hashlib.sha256(w.encode()).digest()))[:850]
    inh=inherit();folder=P/'cross';folder.mkdir(exist_ok=True)
    (P/'cross.targets').write_text(''.join(w+'\n' for w in sorted(ws)))
    def job(w):
        t,m,ks,boxes=domains(w,*inh,False,True);flip=(t,m)!=signature(w)
        cuts=supported(mixed[w],flip);sc=shape_coeff(reg[w],flip)
        f=folder/(w+'.in');c=f.with_suffix('.lin');f.write_text(f'{t} {w} {m} '+' '.join(map(str,ks))+'\n')
        c.write_text(''.join(' '.join(map(str,[*r,v]))+'\n' for r,v in sorted(cuts.items())))
        Path(str(c)+'.s').write_text(''.join(' '.join(map(str,r))+'\n' for r in sc))
        for rect in boxes:
            o=f.with_suffix('.out');subprocess.run([P/'cross_chart',f,'58',o,'search','1800',*map(str,rect),c],check=True,stderr=subprocess.DEVNULL)
            if o.read_text().split()!=[w]:return
        f.with_suffix('.yes').touch()
    with ThreadPoolExecutor(4)as pool:list(pool.map(job,ws))
    (P/'cross.done').touch()
if __name__=='__main__':run()
