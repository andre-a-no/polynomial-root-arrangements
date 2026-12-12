"""Interval certificates in normalized abscissae, including polarized derivative values."""
from base64_stage import *
from functools import lru_cache
import numpy as np,subprocess
import cone63,base62
Q=4096
@lru_cache(maxsize=1)
def binary():
    folder=tempfile.TemporaryDirectory();exe=Path(folder.name)/'blossom'
    subprocess.run(['g++','-O3','-std=c++17',ROOT/'blossom64.cpp',base62.ROOT/'rank62.cpp','-o',exe],check=True)
    return folder,exe
def matrix(w,pr):
    b=np.full((28,28),Q,np.int64);b[np.tril_indices(28)]=0;b[0,27]=Q;b[27,0]=-Q
    if pr:
        M=cone63.mrows(w,None)
        for a,c,sg,val,terms in pr:
            assert 0<=a<c<28 and sg in (-1,1) and val<=cone63.lower(M,a,c,sg,terms)*65536//cone63.D
            u,v=(c,a) if sg==1 else (a,c);b[u,v]=min(b[u,v],-((val*Q)//65536))
    return b
def native(w,dist,mode,tree=None):
    with tempfile.TemporaryDirectory() as td:
        d=Path(td)/'data';o=Path(td)/'tree'
        d.write_text(w+'\n'+' '.join(str(int(x)) for x in dist.flat)+'\n')
        if tree is not None:o.write_text(tree)
        p=subprocess.run([binary()[1],d,str(mode),o],capture_output=True,text=True)
        if mode=='bounds' and p.returncode==3:return None
        p.check_returncode()
        if mode=='bounds':return np.fromstring(p.stdout,dtype=np.int32,sep=' ').reshape(28,28)
        if mode=='check':
            c=int(p.stdout);assert c==len(tree.splitlines());return c
        return o.read_text() if o.exists() else None
def test(w,nodes=35,lp=True):
    pr=cone63.support(w,'lp') if lp else []
    t=native(w,matrix(w,pr),nodes)
    if t:return [pr,t]
def replay(w,p):
    return native(w,matrix(w,p[0]),'check',p[1])
