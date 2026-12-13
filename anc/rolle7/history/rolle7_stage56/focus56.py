"""Branch on disparities between monomial-weighted means; replay every dual exactly."""
from shape56 import *
from collections import Counter
import io
def probe(rows):
    count=len(rows.rows);m=csr_matrix((rows.v,(rows.i,rows.j)),shape=(count,rows.n));lb=np.array([1. if s else 0. for _,s in rows.diag])
    a=hstack((-m,-np.ones((count,1))),format='csr')
    res=linprog(np.r_[np.zeros(rows.n),1.],A_ub=a,b_ub=-lb,bounds=[(1,None)]*rows.n+[(0,None)],method='highs',options={'time_limit':4})
    if not res.success:return None,None
    if res.fun<1e-8:return None,res.x[:-1]
    weights=-res.ineqlin.marginals;ids=np.flatnonzero(weights>1e-11)
    return (exact(rows,ids,weights[ids]) if len(ids) else None),res.x[:-1]
def focus(w,mode,D,cap,bnd):
    original=full_rows(w);rows=makematrix(w,mode,D,original);addbounds(w,mode,D,bnd,rows)
    g,pos=layout(w,*parse(mode.removeprefix('t')));n=sum(len(v) for d,v in g)-1
    ex,slot=basis(n,D);lower=basis(n,D-1)[0];indices=[]
    for f in lower:
        rr=[]
        for i in range(n):
            t=list(f);t[i]+=1;rr.append(slot[tuple(t)])
        indices.append(rr)
    indices=np.array(indices);K=2**18;visits=0
    def visit(lo,hi,depth):
        nonlocal visits
        visits+=1
        if visits>cap or depth>35:return
        pr,z=probe(rows)
        if pr:return ['L',pr]
        if z is None:return
        points=z[indices];points/=points.sum(1,keepdims=True)
        l=points.min(0);h=points.max(0);sgap=h-l
        i=int(np.argmax(sgap))
        if sgap[i]<.00001:return
        split=int(np.rint(K*(l[i]+h[i])/2))
        if split<=lo[i] or split>=hi[i]:return
        cut=[K*int(j==i)-split for j in range(n)];kids=[]
        for side in (-1,1):
            c=len(rows.rows);k=len(rows.i);extend(rows,n,D,tuple(side*a for a in cut))
            low=lo.copy();high=hi.copy()
            if side<0:high[i]=split
            else:low[i]=split
            kid=visit(low,high,depth+1);restore(rows,c,k)
            if kid is None:return
            kids.append(kid)
        return ['B',cut,*kids]
    tree=visit([0]*n,[K]*n,0)
    return visits,tree
def verify_focus(w,mode,D,tree,bnd):
    rows=makematrix(w,mode,D,full_rows(w));addbounds(w,mode,D,bnd,rows)
    g,_=layout(w,*parse(mode.removeprefix('t')));n=sum(len(v) for d,v in g)-1
    def visit(t):
        if t[0]=='L':
            lookup={r:i for i,r in enumerate(rows.labels)};out=[0]*rows.n;strict=False;seen=set()
            for *tag,c in t[1]:
                key=tuple(tag);assert type(c)==int and c>0 and key not in seen;seen.add(key);i=lookup[key]
                for j,k in zip(*rows.rows[i]):out[j]+=c*k
                strict|=rows.diag[i][1]
            assert max(out)<=0 and (min(out)<0 or strict);return len(t[1])
        cmd,cut,l,r=t;assert cmd=='B' and len(cut)==n and all(type(k)==int for k in cut) and any(cut)
        total=1
        for sign,node in [(-1,l),(1,r)]:
            c=len(rows.rows);k=len(rows.i);extend(rows,n,D,tuple(sign*i for i in cut));total+=visit(node);restore(rows,c,k)
        return total
    return visit(tree)
def job_focus(arg):
    w,mode,D,cap,d=arg;n,t=focus(w,mode,D,cap,SD[w])
    (d/f'{w}.{mode}.stats').write_text(str(n))
    if t:(d/f'{w}.{mode}.hits').write_text(json.dumps([w,'f'+mode,json.dumps([D,t],separators=(',',':'))],separators=(',',':'))+'\n')
def main_focus():
    global SD
    d=W/'focus';d.mkdir(exist_ok=True);target=['0102103241352043162010543210','0102103425134203162010543210','0120103241352043162010543210','0120103425134203162010543210']
    md=['t2','6_21234'];D=6;cap=int(sys.argv[1]);SD=both_shapes()
    tasks=[(w,m,D,cap,d) for m in md for w in target]
    with ProcessPoolExecutor(int(sys.argv[2]))as pool:
        for i,_ in enumerate(pool.map(job_focus,tasks)):print(i+1,flush=True)
    (d/'run.json').write_text(json.dumps({'targets':len(target),'words':target,'modes':md,'degree':D,'node_limit':cap}))
if __name__=='__main__':main_focus()
