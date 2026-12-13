"""Simultaneous multi-affine graph hulls for Vieta's formula in all five layers."""
from root57 import *
from itertools import product
from math import isqrt
from scipy.sparse import hstack,vstack,eye
def shrink(l,h,n):
    l=list(l);h=list(h);S=n*(n-1)*Q**2
    for _ in range(4):
        old=(tuple(l),tuple(h));sl=sum(l);sh=sum(h)
        if sl>0 or sh<0:return
        for i in range(n):
            l[i]=max(l[i],h[i]-sh);h[i]=min(h[i],old[0][i]-sl)
        for i in range(1,n):l[i]=max(l[i],l[i-1])
        for i in range(n-2,-1,-1):h[i]=min(h[i],h[i+1])
        if any(a>b for a,b in zip(l,h)):return
        mins=[(a if a>0 else b if b<0 else 0)**2 for a,b in zip(l,h)];maxs=[max(a*a,b*b) for a,b in zip(l,h)]
        mi,ma=sum(mins),sum(maxs)
        if mi>S or ma<S:return
        for i in range(n):
            cap=isqrt(S-mi+mins[i]);l[i]=max(l[i],-cap-1);h[i]=min(h[i],cap+1)
            lower=S-ma+maxs[i]
            if lower>0:
                t=isqrt(lower)
                if h[i]<t:l[i],h[i]=l[i],min(h[i],-t)
                elif l[i]>-t:l[i]=max(l[i],t)
        if any(a>b for a,b in zip(l,h)):return
        if old==(tuple(l),tuple(h)):break
    return tuple(l),tuple(h)
def subboxes(l,h,n,depth):
    pair=shrink(l,h,n)
    if pair is None:return []
    l,h=pair;diff=[b-a for a,b in zip(l,h)];i=diff.index(max(diff))
    if depth==0 or diff[i]<2:return [pair]
    t=(l[i]+h[i])//2
    return subboxes(l,h[:i]+(t,)+h[i+1:],n,depth-1)+subboxes(l[:i]+(t,)+l[i+1:],h,n,depth-1)
def ecoeff(v):
    coeff=[1]
    for x in v:coeff=[i-x*j for i,j in zip(coeff+[0],[0]+coeff)]
    return coeff
class Hull:
    def __init__(self,w,lo,hi,depth):
        self.base=Data(w,start(w));self.layers=[];self.empty=False
        for n in range(3,8):
            ids=roots(w,n);cells=subboxes(tuple(lo[i] for i in ids),tuple(hi[i] for i in ids),n,depth)
            vertices=sorted({v for l,h in cells for v in product(*[([a,b] if a!=b else [a]) for a,b in zip(l,h)])})
            if not vertices:self.empty=True;return
            cols=[] # One equality per physical coordinate and per elementary coefficient.
            for j,i in enumerate(ids):
                col=var(i);col[i]=-Q;cols.append((col,[v[j] for v in vertices]))
            polys=[ecoeff(v) for v in vertices]
            for j in range(2,n+1):
                col=[0]*(NV+1);q=comb(n,j)*Q**j
                if j==2:col[-1]=q
                else:col[28+j-3]=-q*B[j-3]
                cols.append((col,[co[j] for co in polys]))
            self.layers.append([(c,vs,max(1,*map(abs,c),*map(abs,vs))) for c,vs in cols])
    def solver(self):
        rr=self.base.rows;sc=self.base.maxima;lo,hi=self.base.box
        grid=[len(layer[0][1]) for layer in self.layers];dim=NV+sum(grid);nr=len(rr)+sum(len(s)+1 for s in self.layers)
        ri=[];ci=[];va=[];ll=[];uu=[]
        def add(vec,vs,off,scale,eq):
            k=len(ll)
            for i,a in enumerate(vec[:-1]):
                if a:ri.append(k);ci.append(i);va.append(a/scale)
            for j,a in enumerate(vs):
                if a:ri.append(k);ci.append(off+j);va.append(a/scale)
            ll.append(-vec[-1]/scale);uu.append(ll[-1] if eq else 1.e30)
        for row,d in zip(rr,sc):add(row,[],0,d,False)
        off=NV
        for layer,length in zip(self.layers,grid):
            v=[0]*(NV+1);v[-1]=-1;add(v,[1]*length,off,1,True)
            for col,vs,d in layer:add(col,vs,off,d,True)
            off+=length
        # Both directions of each equality receive a shared artificial relaxation.
        sm=csr_matrix((va,(ri,ci)),shape=(nr,dim));ne=len(rr)
        ext=vstack((sm,-sm[ne:]),format='csr');rhs=ll+[-z for z in uu[ne:]];m=len(rhs)
        a=hstack((ext,np.ones((m,1))),format='csr');hh=core.HighsLp();hh.num_col_=dim+1;hh.num_row_=m
        hh.col_lower_=[*map(float,lo)]+[0.]*(dim-NV+1);hh.col_upper_=[*map(float,hi)]+[1.]*(dim-NV)+[1.e20]
        hh.col_cost_=[0.]*dim+[1.];hh.row_lower_=rhs;hh.row_upper_=[1.e30]*m
        mm=hh.a_matrix_;mm.format_=core.MatrixFormat.kRowwise;mm.start_=a.indptr;mm.index_=a.indices;mm.value_=a.data
        opt=core._Highs();opt.setOptionValue('output_flag',False);opt.setOptionValue('threads',1);opt.setOptionValue('solver','simplex');opt.passModel(hh)
        return opt,dim,nr
    def weights(self,opt,nr):
        y=np.asarray(opt.getSolution().row_dual);ne=len(self.base.rows)
        a=np.r_[y[:ne],y[ne:nr]-y[nr:]];pr=[];j=ne
        for i in range(ne):
            q=round(MULT*a[i])
            if q>0:pr.append([i,q])
        for k,layer in enumerate(self.layers):
            j+=1 # normalization is incorporated exactly by minimizing over a simplex.
            for h in range(len(layer)):
                q=round(MULT*a[j]);j+=1
                if q:pr.append([k,h,q])
        return pr
    def exact(self,cost,pr):
        z=[v*UNIT for v in cost];g=[[0]*len(s[0][1]) for s in self.layers];seen=set()
        for *tag,k in pr:
            key=tuple(tag);assert type(k)==int and key not in seen;seen.add(key)
            if len(tag)==1:
                i=tag[0];assert 0<=i<len(self.base.rows) and k>0;row=self.base.rows[i];scale=self.base.maxima[i]
            else:
                j,i=tag;assert 0<=j<len(self.layers) and 0<=i<len(self.layers[j]);row,vs,scale=self.layers[j][i]
            a=k*UNIT//(scale*MULT)
            for i,v in enumerate(row):
                if v:z[i]-=a*v
            if len(tag)==2:g[j]=[s-a*t for s,t in zip(g[j],vs)]
        lo,hi=self.base.box
        return z[-1]+sum(v*(a if v>=0 else b) for v,a,b in zip(z[:-1],lo,hi))+sum(min(v) for v in g)
def iteration(w,lo,hi,depth):
    h=Hull(w,lo,hi,depth)
    if h.empty:return 'EMPTY',None
    lp,dim,nr=h.solver();lp.run()
    if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:return 'STOP',None
    if lp.getObjectiveValue()>1.e-10:
        pr=h.weights(lp,nr)
        if h.exact([0]*(NV+1),pr)>0:return 'PROOF',pr
        return 'STOP',None
    lp.changeColBounds(dim,0.,0.);steps=[];ix=np.r_[np.arange(NV),dim].astype(np.int32)
    for i in range(28):
        if lo[i]==hi[i]:continue
        for sg in (1,-1):
            cost=np.zeros(NV+1);cost[i]=sg;lp.changeColsCost(NV+1,ix,cost);lp.run()
            if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            old=lo[i] if sg==1 else -hi[i]
            if lp.getObjectiveValue()*Q<old+.99999:continue
            pr=h.weights(lp,nr);c=var(i);c[i]=sg;v=h.exact(c,pr)*Q//UNIT
            if v>old:steps.append([i,sg,v,pr])
    return 'STEP',steps
def update(lo,hi,s):
    for i,sg,v,p in s:
        if sg==1:lo[i]=max(lo[i],v)
        else:hi[i]=min(hi[i],-v)
def run(w,depths):
    lo,hi=initial(w);hist=[]
    for dp in depths:
        res,p=iteration(w,lo,hi,dp)
        if res in ('PROOF','EMPTY'):return [hist,dp,p]
        if res=='STOP':return
        hist.append([dp,p]);update(lo,hi,p)
        if any(a>b for a,b in zip(lo,hi)):return [hist,-1,None]
def verify(w,p):
    hist,dp,end=p;lo,hi=initial(w);total=0
    for d,s in hist:
        assert 0<=d<=10;h=Hull(w,lo,hi,d);assert not h.empty
        for i,sg,v,pr in s:
            assert 0<=i<28 and sg in (-1,1);c=var(i);c[i]=sg
            assert v<=Q*h.exact(c,pr)//UNIT
            total+=1
        update(lo,hi,s)
    if dp==-1:assert any(a>b for a,b in zip(lo,hi))
    else:
        assert 0<=dp<=10;h=Hull(w,lo,hi,dp)
        if end is None:assert h.empty
        else:assert not h.empty and h.exact([0]*(NV+1),end)>0
    return total+1
def job(args):
    j,ws,depths,d=args
    with (d/f'{j}.hits').open('w')as f:
        for w in ws:
            p=run(w,depths)
            if p:print(json.dumps([w,'v',p],separators=(',',':')),file=f,flush=True)
def main():
    from project57 import ordered
    name,N,plan,workers=sys.argv[1:];ds=list(map(int,plan.split(',')));ws=ordered()[:int(N)];d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(i,ws[i:i+2],ds,d) for i in range(0,len(ws),2)]
    with ProcessPoolExecutor(int(workers)) as pool:
        for j,_ in enumerate(pool.map(job,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'depths':ds,'grid':Q}))
if __name__=='__main__':main()
