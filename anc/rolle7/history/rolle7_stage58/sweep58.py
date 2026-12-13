from base58 import *
from neighbor57 import records,seed,features
from prev_certify_new import bracket_certificate
from controls import verify
from scipy.spatial import cKDTree
import numpy as np,subprocess
from concurrent.futures import ThreadPoolExecutor
def main():
    known,base=dataset();sources=dict(records());order=sorted(known);k=32;target=sorted(base);d=WORK/'sweep';d.mkdir(parents=True,exist_ok=True)
    tree=cKDTree(np.array(list(map(features,order)),float));_,indices=tree.query(np.array(list(map(features,target)),float),k=k,p=1)
    runs=[[] for _ in range(5)];cached={}
    for i,(w,ix) in enumerate(zip(target,indices)):
        for t in ix:
            v=order[t];src=min(v,v[::-1])
            if src not in cached:cached[src]=seed(src,sources[src])
            z=cached[src] if src==v else [1-x for x in reversed(cached[src])]
            if min(np.diff(z))>1.e-14:runs[i%5].append(' '.join(map(str,[w,*z])))
    exe=d/'seek';subprocess.run(['g++','-std=c++17','-O3',ROOT/'sweep.cpp','-o',exe],check=True)
    def job(j):
        inp=d/f'{j}.in';out=d/f'{j}.out';inp.write_text('\n'.join(runs[j])+'\n');return list(map(int,subprocess.check_output([exe,inp,out],text=True).split())),out.read_text().splitlines()
    with ThreadPoolExecutor(5)as e:results=list(e.map(job,range(5)))
    stats=[sum(z[0][i] for z in results) for i in range(5)];cert={}
    for _,ls in results:
        for l in ls:
            w,*r=l.split();r=list(map(int,r));c=[1]
            for j in r:c=[a-j*b for a,b in zip(c+[0],[0]+c)]
            h=bracket_certificate(c,max(r),80)
            if h and h[0]==w:verify(*h);cert[w]=h[1]
    result=dict(targets=len(target),seeds=stats[0],root_sweeps=stats[1],eligible_intervals=stats[2],sampled=stats[3],raw=stats[4],witnesses=cert)
    (d/'run.json').write_text(json.dumps(result));print(stats,len(cert),flush=True)
if __name__=='__main__':main()
