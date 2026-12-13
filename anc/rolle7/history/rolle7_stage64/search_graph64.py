"""Try previously successful deformations on words in a new remainder."""
from base64_stage import *
from verify64 import replay_graph
from graphcontrol64 import adapt,CUSTOM
def profile(w):
    return [i for d in '0123456' for i,c in enumerate(w) if c==d]
def propose(source,target,p):
    kind,z,g,a=p;new=adapt(target,source,kind,a)
    if new is None:return
    yield [kind,z,g,new]
    for j,h in enumerate(new):
        if kind in ('freejets','freefinite'):
            trial=[h-1,h+1];limit=28
        elif h%2:
            trial=[2*i+1 for i,c in enumerate(target) if c==target[h//2] and i!=h//2];limit=56
            trial=sorted(trial,key=lambda x:abs(x-h))[:2]
        else:trial=[h-2,h+2];limit=56
        for v in trial:
            b=new.copy();b[j]=v
            if min(b)<0 or max(b)>limit or sorted(b)!=b:continue
            if kind not in ('freejets','freefinite') and len([t for t in b if t%2])!=len({t for t in b if t%2}):continue
            yield [kind,z,g,b]
def scan(known,rem,ws,waves,limit):
    sources=[]
    for wave in waves:
        for w,(p,c) in wave.items():
            src=w
            if p[0]=='reverse':src=w[::-1];p=p[1]
            if p[0] in CUSTOM:sources.append((profile(src),src,p))
    full=rem|{w[::-1]for w in rem}
    for w in ws:
        best=None
        for v in (w,w[::-1]):
            vec=profile(v);near=sorted(sources,key=lambda item:sum(abs(x-y)for x,y in zip(vec,item[0])))
            seen=set()
            for _,src,p in near[:limit]:
                for q in propose(src,v,p):
                    a=str(q)
                    if a in seen:continue
                    seen.add(a);n=replay_graph(v,q,known,full)
                    if n:
                        best=[q if v==w else ['reverse',q],n];break
                if best:break
            if best:break
        if best:yield w,best
def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('words',nargs='*');parser.add_argument('--templates',type=int,default=10)
    a=parser.parse_args();k,_=dataset();r=ROOT/'results';rem=set(lines(r/'unresolved_canonical.txt.gz'));ws=a.words or sorted(rem)
    if not set(ws)<=rem:parser.error('word outside the current remainder')
    waves=json.loads((r/'graphs.json').read_text())
    for w,p in scan(k,rem,ws,waves,a.templates):print(json.dumps([w,p]),flush=True)
if __name__=='__main__':main()
