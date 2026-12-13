from base55 import *
from cone55 import times,plus,scale
from mixed55 import layout,cuts,spec
from shapes55 import polynomial
from descartes55 import interval
from functools import lru_cache
from itertools import combinations_with_replacement
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from search53 import both_shapes,qbounds
import math,subprocess
@lru_cache(maxsize=12)
def build(base,geom):
    p,marks,dim=polynomial(base,geom);assert base-len(geom)+1==2
    one={(0,)*dim:1}
    @lru_cache(None)
    def power(i,n):return times(power(i,n-1),marks[i]) if n else one
    @lru_cache(None)
    def weights(a,b,d,k):
        n=7-d;out=[]
        for j,c in enumerate(p[d:]):
            if not c:continue
            co=[scale(times(power(a,j-h),power(b,h)),math.comb(k,h)*math.comb(n-k,j-h)) for h in range(max(0,j-n+k),min(k,j)+1)]
            fac=420*math.factorial(j+d)//(math.factorial(j)*math.comb(n,j))
            assert fac*math.factorial(j)*math.comb(n,j)==420*math.factorial(j+d)
            out.append(scale(times(c,plus(*co)),fac))
        return plus(*out)
    @lru_cache(None)
    def exps(k):return [tuple(ids.count(i) for i in range(dim)) for ids in combinations_with_replacement(range(dim),k)]
    P0=[];ordinary=[];forms=[];seen={}
    def reg(poly,d,level):
        cols=exps(d);v=tuple(poly.get(c,0)*math.prod(math.factorial(k) for k in c) for c in cols)
        if not level:
            g=math.gcd(*v)
            if not g:return 0
            v=tuple(i//g for i in v)
        tag=(level,d,v)
        if tag in seen:return seen[tag]
        idx=len(P0)+1;P0.append((d,v));seen[tag]=idx
        if not level:seen[level,d,tuple(-i for i in v)]=-idx
        return idx
    for a in range(len(marks)):
        for b in range(a+1,len(marks)):
            for d in range(2,7):
                for i in range(8-d):
                    idx=reg(weights(a,b,d,i),7-d,False)
                    if idx:ordinary.append((a,b,d,i,idx))
            G=[weights(a,b,1,k) for k in range(7)]
            for i in range(7):
                for j in range(i+1,8):
                    # Differences between ordinary Bernstein coefficients of the unknown P.
                    v=scale(plus(*G[i:j]),420//(j-i));idx=reg(v,6,True)
                    forms.append((a,b,i,j,idx))
    return P0,ordinary,forms
def lists(w,base,ranks):
    geom,points=layout(w,base,ranks);p,ordinary,forms=build(base,geom)
    vals={(a,b):interval(w,points[a],points[b]) for a in range(len(points)) for b in range(a+1,len(points))}
    signs=set();low=set();high=set()
    for a,b,d,i,idx in ordinary:
        s=vals[a,b][d][i]
        if s in (1,-1):signs.add(s*idx)
    for a,b,i,j,idx in forms:
        seq=vals[a,b][0];s,t=seq[i],seq[j]
        if s!=2 and t!=2 and s*t<=0 and s!=t:
            sense=(t-s)*(1 if points[a]<points[b] else -1)
            (high if sense>0 else low).add(idx)
        if j==i+1:
            v=vals[a,b][1][i]
            if v in (-1,1):(high if v>0 else low).add(idx)
    return sorted(signs),sorted(low),sorted(high)
def encode(a,b):return 1000000000+10000*a+b
def makebin():
    src=(P/'cone55.cpp').read_text();i=src.index('        in>>count;for(int j=0;j<count;j++)')
    src=src[:i]+'''        int nl,nu;in>>nl;std::vector<int> lower(nl);for(int& x:lower)in>>x;
        in>>nu;std::vector<int> upper(nu);for(int& x:upper)in>>x;
        // Nominate pairs at control coordinates; every accepted leaf rechecks all coefficients.
        std::set<std::pair<int,int>> relevant;int sz=spaces[6].idx.size();
        for(int k=0;k<sz;k++){
            std::vector<std::pair<double,int>> l,h;
            for(int i:lower)l.push_back({-polys[i].x[k],i});for(int i:upper)h.push_back({polys[i].x[k],i});
            int m=std::min<int>(4,l.size()),n=std::min<int>(4,h.size());
            std::partial_sort(l.begin(),l.begin()+m,l.end());std::partial_sort(h.begin(),h.begin()+n,h.end());
            for(int a=0;a<m;a++)for(int b=0;b<n;b++)if(l[a].first+h[b].first<=0)relevant.emplace(l[a].second,h[b].second);
        }
        for(auto [a,b]:relevant){Vec z=polys[b].x;for(int k=0;k<sz;k++)z[k]-=polys[a].x[k];rows.push_back({1000000000+10000*a+b,6,z});}
'''+src[i:]
    f=W/'bern.cpp';f.write_text('#include <set>\n'+src);exe=W/'bern';subprocess.run(['g++','-O3','-std=c++17',f,'-o',exe],check=True)
def worker(arg):
    mode,geom,zz,j,cap=arg;d=W/mode;base,ranks=spec(mode[1:]);sysfile=d/f'{j}.system';p=build(base,geom)[0];assert len(p)<10000
    with sysfile.open('w')as h:
        print(len(geom[0])+len(ranks)-1,len(p),file=h)
        for deg,v in p:print(deg,*v,file=h)
    f=sysfile.with_suffix('.in');o=f.with_suffix('.proof');groups={}
    with f.open('w')as h:
        for w,sb,qb in zz:
            pts=layout(w,base,ranks)[1];sig=tuple(tuple(w[:i].count(str(k)) for k in range(7)) for i in pts)
            cs=cuts(w,base,ranks,sb,qb);z=sig,tuple(cs)
            if z in groups:groups[z].append(w);continue
            groups[z]=[w];rs,l,u=lists(w,base,ranks)
            print(w,len(rs),*rs,len(l),*l,len(u),*u,len(cs),*(v for row in cs for v in row),file=h)
    f.with_suffix('.classes.gz').write_bytes(gzip.compress(json.dumps({v[0]:v for v in groups.values()},separators=(',',':')).encode(),mtime=0))
    subprocess.run([W/'bern',sysfile,f,o,str(cap)],check=True)
def run():
    makebin();modes=sys.argv[1].split(',');n=int(sys.argv[2]);sb=both_shapes();qb=qbounds();jobs=[];targets={}
    for mode in modes:
        base,ranks=spec(mode[1:]);d=W/mode;d.mkdir(exist_ok=True);ws=ordered(mode)[:n];targets[mode]=ws;groups=defaultdict(list)
        for w in ws:groups[layout(w,base,ranks)[0]].append((w,sb[w],qb[w]))
        for j,(g,ls) in enumerate(groups.items()):jobs.append((mode,g,ls,j,int(sys.argv[4])))
    with ProcessPoolExecutor(int(sys.argv[3]))as pool:
        for i,_ in enumerate(pool.map(worker,jobs)):print(i+1,len(jobs),flush=True)
    for m,ws in targets.items():(W/m/'targets.txt').write_text('\n'.join(sorted(ws))+'\n')
if __name__=='__main__':run()
