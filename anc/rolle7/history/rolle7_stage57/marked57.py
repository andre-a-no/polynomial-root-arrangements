"""Mean-value inequalities at every root in the word, in joint normalized coordinates."""
from root57 import *
from strong57 import matrix,verified
from project57 import ordered
@lru_cache(maxsize=256)
def begin(w):
    rows=list(start(w));A,E=matrix(w)
    for r in A:
        z=[-int(r[0]),*(int(a)-int(b) for a,b in zip(r,r[1:])),int(r[-1]),0,0,0,0,0,0]
        rows.append(norm(z))
    return list(dict.fromkeys(rows))
def sections(w,l,h):
    rows=[];T=4
    for i,(lo,hi) in enumerate(zip(l,h)):
        for n in range(3,8):
            layer=roots(w,n);der=roots(w,n-1)
            def dist(j):
                a,b=lo-h[j],hi-l[j]
                if i==j:return 0,0
                return (max(0,a),b) if i>j else (a,min(0,b))
            minval,maxval=product_bound(dist(j) for j in layer)
            for t in {lo,hi}:
                f=val(n,t);sl=su=0
                for m in range(T):
                    rem=[]
                    for j in der:
                        a,b=dist(j);A=t-h[j];C=t-l[j]
                        low=min((T-k)*A+k*a for k in (m,m+1));high=max((T-k)*C+k*b for k in (m,m+1))
                        rem.append((low,high))
                    L,U=product_bound(rem);sl+=n*L;su+=n*U
                factor=T**n
                a,b=(sl,su) if t==hi else (su,sl)
                for sg,c,v in [(1,a,minval),(-1,b,maxval)]:
                    z=[sg*factor*x for x in f];z[i]+=sg*c*Q;z[-1]-=sg*(c*t+factor*v)
                    rows.append(norm(z))
    return rows
def restrict(w,l,h):
    rows=[]
    for i,(a,b) in enumerate(zip(l,h)):
        z=var(i);z[i]=Q;z[-1]=-a;rows.append(tuple(z));z=var(i);z[i]=-Q;z[-1]=b;rows.append(tuple(z))
    return rows
def model57(w,l,h,use):
    rows=begin(w)+restrict(w,l,h)
    if use:rows+=envelopes(w,l,h)+sections(w,l,h)
    return Data(w,rows)
def iteration(w,l,h,use):
    data=model57(w,l,h,use);lp=data.solver();lp.run()
    if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:return 'STOP',None
    if lp.getObjectiveValue()>1.e-10:
        f=dual(lp)
        if data.exact([0]*(NV+1),f)>0:return 'PROOF',f
        return 'STOP',None
    lp.changeColBounds(NV,0.,0.);steps=[];ix=np.arange(NV+1,dtype=np.int32)
    for i in range(28):
        if l[i]==h[i]:continue
        for sign in (1,-1):
            v=np.zeros(NV+1);v[i]=sign;lp.changeColsCost(NV+1,ix,v);lp.run()
            if lp.getModelStatus()!=core.HighsModelStatus.kOptimal:continue
            old=l[i] if sign>0 else -h[i]
            if lp.getObjectiveValue()*Q<old+.99999:continue
            p=dual(lp);c=var(i);c[i]=sign;value=Q*data.exact(c,p)//UNIT
            if value>old:steps.append([i,sign,value,p])
    return 'STEP',steps
def upd(l,h,steps):
    for i,sg,v,p in steps:
        if sg>0:l[i]=max(l[i],v)
        else:h[i]=min(h[i],-v)
def choose(w,l,h):
    weights={0:.1,1:.28,2:1,3:.90,4:2.6,5:0,6:0}
    i=max(range(28),key=lambda j:weights[int(w[j])]*(h[j]-l[j]))
    return i,(l[i]+h[i])//2
def run(w,depth,basecap,subcap):
    def visit(l,h,d,first):
        history=[]
        for k in range(basecap if first else subcap):
            use=not first or bool(k);status,p=iteration(w,l,h,use)
            if status=='PROOF':return [history,['F',use,p]]
            if status=='STOP':return
            if not p:break
            history.append([use,p]);upd(l,h,p)
            if any(a>b for a,b in zip(l,h)):return [history,['E']]
        if d==0:return
        i,t=choose(w,l,h)
        if not l[i]<t<h[i]:return
        l0=l.copy();h0=h.copy();h0[i]=t
        a=visit(l0,h0,d-1,False)
        if not a:return
        l0=l.copy();h0=h.copy();l0[i]=t
        b=visit(l0,h0,d-1,False)
        if b:return [history,['B',i,t,a,b]]
    return visit(*initial(w),depth,True)
def replay(w,pr):
    def visit(l,h,node):
        hist,last=node;count=0
        for use,steps in hist:
            data=model57(w,l,h,use)
            for i,sg,v,p in steps:
                assert 0<=i<28 and sg in (-1,1);c=var(i);c[i]=sg
                assert v<=Q*data.exact(c,p)//UNIT
                count+=1
            upd(l,h,steps)
        if last[0]=='E':
            assert any(a>b for a,b in zip(l,h))
        elif last[0]=='F':
            _,use,p=last;assert model57(w,l,h,use).exact([0]*(NV+1),p)>0
        else:
            tag,i,t,a,b=last;assert tag=='B' and 0<=i<28 and l[i]<t<h[i]
            l0=l.copy();h0=h.copy();h0[i]=t;count+=visit(l0,h0,a)
            l0=l.copy();h0=h.copy();l0[i]=t;count+=visit(l0,h0,b)
        return count+1
    return visit(*initial(w),pr)
def batch(args):
    j,ws,dp,bc,sc,d=args
    with (d/f'{j}.hits').open('w')as f:
        for w in ws:
            pr=run(w,dp,bc,sc)
            if pr:print(json.dumps([w,'m',pr],separators=(',',':')),file=f,flush=True)
def main():
    name,N,depth,bc,sc,workers=sys.argv[1:7];offset=int(sys.argv[7]) if len(sys.argv)>7 else 0;ws=sorted(pending(),key=lambda w:hashlib.sha256(('marked57'+w).encode()).digest())[offset:offset+int(N)]
    from strong57 import inputs
    from regional52 import inherit
    inputs();inherit();d=WORK/name;d.mkdir(exist_ok=True)
    jobs=[(i,ws[i:i+2],int(depth),int(bc),int(sc),d) for i in range(0,len(ws),2)]
    with ProcessPoolExecutor(int(workers))as pool:
        for j,_ in enumerate(pool.map(batch,jobs)):
            if (j+1)%10==0:print(j+1,len(jobs),flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(ws),'depth':depth,'offset':offset,'rounds':[bc,sc]}))
if __name__=='__main__':main()
