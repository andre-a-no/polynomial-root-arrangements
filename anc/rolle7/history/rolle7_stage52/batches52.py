from base52 import *
from scan52 import load_bounds,halfspaces,vectors,chart_binary
from brackets52 import specs
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import subprocess,time,zlib
G=65536;D=2**26
def rule_rows(w,proof,flip):
    ds={i:(v,e) for i,v,e,c in proof};out=[]
    for k,(i,a,b) in enumerate(specs(w)):
        vl,el=ds.get(2*k,(0,0));vh,eh=ds.get(2*k+1,(-D,0))
        L=G*vl//D;H=-((G*vh)//D);E=(el*G+D-1)//D;F=(eh*G+D-1)//D
        if flip:i,a,b,L,H,E,F=27-i,27-b,27-a,G-H,G-L,F,E
        if L or H<G or a==-1 or b==28:out.append((i,a,b,L,H,E,F))
    return sorted(out)
def closed(path):
    if not path.exists():return False
    with path.open('rb') as f:
        try:
            f.seek(-4,2);tail=f.read(4)
            if int.from_bytes(tail,'little')<100000:return False
        except OSError:return False
    # Incomplete active gzip streams have no end-of-stream marker.
    z=zlib.decompressobj(31);z.decompress(path.read_bytes());return z.eof
def job(item):
    phase,rev,shard,old,nshards=item;num=f'{shard:02}';path=P/phase/(num+'.gz')
    while not closed(path):time.sleep(4)
    name=phase+('_b' if rev else '_a');directory=P/name/num;directory.mkdir(exist_ok=True,parents=True)
    records=[json.loads(s) for s in lines(path)];ws=[];gs=defaultdict(list)
    for row in records:
        w=row[0];ws.append(w);t,q,p,flip=key(w,rev)
        if phase=='bracket':bp=old[w];rs=rule_rows(w,row[1],flip)
        else:
            bp=[min(d)*G for d in vectors()]
            for j,b,*_ in row[2]:bp[j]=b
            rs=[]
        gs[t].append((q,p,halfspaces(bp,flip),w[::-1] if flip else w,rs))
    for t,items in sorted(gs.items(),key=lambda z:-len(z[1])):
        items.sort();f=directory/(t+'.in');c=f.with_suffix('.cuts');pr=f.with_suffix('.proof')
        f.write_text(''.join(f'{t} {q} {p}\n' for q,p,_,_,_ in items))
        c.write_text(''.join(f'{t} {q} {p} {len(cu)}\n'+''.join(' '.join(map(str,row))+'\n' for row in cu) for q,p,cu,_,_ in items))
        if phase=='bracket':
            spec=f.with_suffix('.bounds');spec.write_text(''.join(f'{t} {q} {p} {ww} {len(rr)}\n'+''.join(' '.join(map(str,row))+'\n' for row in rr) for q,p,_,ww,rr in items))
            args=[P/'full_chart',f,pr,'11000','49',c,spec]
        else:args=[chart_binary(),f,pr,'22000','50',c]
        subprocess.run(args,check=True)
    (directory/'words').write_text(''.join(w+'\n' for w in sorted(ws)));(directory/'done').touch()
def run(phase,nshards,rev,workers):
    old=load_bounds(True) if phase=='bracket' else {}
    name=phase+('_b' if rev else '_a')
    with ThreadPoolExecutor(workers)as pool:list(pool.map(job,[(phase,rev,j,old,nshards) for j in range(nshards)]))
    ws=sorted(w for j in range(nshards) for w in (P/name/f'{j:02}'/'words').read_text().split())
    (P/(name+'.targets')).write_text(''.join(w+'\n' for w in ws));(P/(name+'.done')).touch()
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),bool(int(sys.argv[3])),int(sys.argv[4]))
