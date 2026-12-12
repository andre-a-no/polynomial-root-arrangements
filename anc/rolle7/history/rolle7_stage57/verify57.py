from base57 import *
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import os
def runone(x):
    w,m,p=x
    if m=='y':
        from fused57 import verify
        return verify(w,p)
    if m=='u':
        from root57 import check
        return check(w,p)
    if m=='v':
        from hull57 import verify
        return verify(w,p)
    if m=='m':
        from marked57 import replay
        return replay(w,p)
    if m=='z':
        from parallel57 import verify
        return verify(w,p)
    if m[0]=='s':
        from square57 import verify
        return verify(w,m[1:],p)
    if m[0]=='b':
        from box57 import check
        return check(w,m[1:],p)
    if m[0]=='p':
        from project57 import verify
        return verify(w,m[1:],p)
    if m[0]=='a':
        from verify56 import replay
        return replay((w,m,p))
    if m[0]=='d':
        from minor57 import verify
        return verify(w,p)
    if m[0]=='i':
        from implicit57 import verify
        return verify(w,p)
    raise ValueError(m)
def prepare(xs):
    from strong57 import verified
    verified({w for w,m,p in xs if m[0] in 'bsmzdicy'})
def gather():
    ignored={tuple(l.split(' ',2)[:2]) for f in WORK.glob('rejected') for l in f.read_text().splitlines()}
    out={}
    for f in WORK.rglob('*.hits'):
        for line in f.read_text().splitlines():
            if not line.endswith(']'):continue
            w,m,p=json.loads(line)
            digest=hashlib.sha256(json.dumps([w,m,p],separators=(',',':')).encode()).hexdigest()
            if (w,digest) in ignored:continue
            v=len(gzip.compress(line.encode(),compresslevel=1,mtime=0))
            if w not in out or v<out[w][0]:out[w]=v,(w,m,p)
    return {w:x for w,(n,x) in out.items()}
def checked(x):
    try:return (runone(x),None)
    except Exception as e:return (None,repr(e))
def audit(N):
    hits=gather();old=set()
    if (WORK/'passed').exists():old=set((WORK/'passed').read_text().splitlines())
    xs=list(hits.values())
    def ident(x):return x[0]+' '+hashlib.sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()
    recent=[x for x in xs if ident(x) not in old]
    if recent:
        prepare(recent)
        with ProcessPoolExecutor(N)as pool,(WORK/'passed').open('a')as f:
            for x,(k,error) in zip(recent,pool.map(checked,recent)):
                if error is None:print(ident(x),file=f,flush=True)
                else:
                    with (WORK/'rejected').open('a')as reject:print(ident(x),error,file=reject)
    print(len(xs),'different words;',len(recent),'new exact replays',flush=True)
if __name__=='__main__':
    if (ROOT/'summary.json').exists():
        from release57 import replay
        replay(int(sys.argv[1]) if len(sys.argv)>1 else 4)
    else:audit(int(sys.argv[1]))
