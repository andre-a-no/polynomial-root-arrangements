from base55 import *
import numpy as np,subprocess,math
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
from scipy.optimize import linprog
from farkas52 import prove
from regional52 import matrices,inherit
from harmonic52 import new_rows
from spectral53 import data
def make(w,bin,triples):
    with TemporaryDirectory()as d:
        d=Path(d);(d/'w').write_text(w);subprocess.run([bin,d/'w',d/'o',str(triples)],check=True)
        return np.fromfile(d/'o',dtype=np.int8).reshape(-1,9).astype(np.int32)
def linear(w,r):
    r=r[r[:,0]+r[:,1]==6]
    v=np.zeros((len(r),28),np.int32);ids=np.arange(len(r));mid=w.index('6')
    for j in range(3):np.add.at(v,(ids,r[:,2+j]),r[:,5+j])
    v[:,mid]-=7-r[:,0];v=-np.cumsum(v,axis=1)[:,:27]
    v1=np.vstack((v[r[:,8]!=-1],-v[r[:,8]!=1]));v1=v1[(v1<0).any(axis=1)]
    return np.unique(v1//np.gcd.reduce(abs(v1),axis=1)[:,None],axis=0)
def tangent(w,row,normal,den):
    d,h,a,b,c,i,j,k,s=map(int,row);assert s in (-1,0) and h==5-d
    # In centered coordinates: squared norm of (sum of knots, individual knots) <= n(n-1)R^2.
    v=np.zeros(28,np.int64);n=7-d
    for p,m,t in zip((a,b,c),(i,j,k),normal[1:]):v[p]-=m*(normal[0]+t)
    v[w.index('6')]-=v.sum()
    radius=math.isqrt(n*(n-1)*(normal[0]**2+i*normal[1]**2+j*normal[2]**2+k*normal[3]**2))
    if radius**2!=n*(n-1)*(normal[0]**2+i*normal[1]**2+j*normal[2]**2+k*normal[3]**2):radius+=1
    v[w.index('6')]-=radius;v[w.rindex('5')]+=radius
    g=-np.cumsum(v)[:27];return g//math.gcd(*map(int,g)) if any(g) else g
def solve(args):
    w,buf,mode=args;A,E=matrices(w);_,raw,_=json.loads(gzip.decompress(buf));A=np.unique(np.vstack((A,new_rows(w,raw))),axis=0)
    r=make(w,W/'hermite',int(mode=='triple'));B=linear(w,r);A=np.vstack((A,B));tans=[]
    q=r[(r[:,0]+r[:,1]==5)&(r[:,8]<=0)];n=7-q[:,0]
    for step in range(9):
        sol=linprog(np.ones(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
        if sol.status==2:
            proof=prove(A,E)
            if proof:return w,[tans,proof]
            break
        if not sol.success:break
        x=np.r_[0,np.cumsum(sol.x)];x-=x[w.index('6')];x/=x[w.rindex('5')]
        cts=q[:,5:8];u=x[q[:,2:5]];total=(u*cts).sum(axis=1)
        loss=total**2+(u*u*cts).sum(axis=1)-n*(n-1);ids=np.flatnonzero(loss>0.000002)
        if not len(ids):break
        ids=ids[np.argsort(-loss[ids])[:20]];extra=[]
        for h in ids:
            row=q[h];normal=np.rint(np.r_[total[h],u[h]]*4096).astype(int).tolist()
            v=tangent(w,row,normal,1)
            if v@sol.x<-.00001:extra.append(v);tans.append([row.tolist(),normal])
        if not extra:break
        A=np.vstack((A,extra))
    return w,None
def run():
    mode=sys.argv[1];ws=ordered(mode)[:int(sys.argv[2])];d=W/mode;d.mkdir(exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17',P/'hermite55.cpp','-o',W/'hermite'],check=True);ds=data();inherit()
    with ProcessPoolExecutor(int(sys.argv[3]))as pool:
        for i,(w,p) in enumerate(pool.map(solve,((w,ds[w],mode)for w in ws),chunksize=2)):
            if p:(d/(w+'.json.gz')).write_bytes(gzip.compress(json.dumps(p,separators=(',',':')).encode(),mtime=0))
            if i%100==99:print(i+1,flush=True)
    (d/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
