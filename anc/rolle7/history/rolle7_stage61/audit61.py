from base61 import *
from concurrent.futures import ProcessPoolExecutor
def check_one(case):
    w,method,p=case
    if method=='P':
        from polar61 import replay
        return replay(w,p)
    if method=='T':
        from slots61 import replay
        return replay(w,p)
    if method=='A':
        from mean61 import replay
        return replay(w,p)
    if method=='I':
        from area61 import replay
        return replay(w,p)
    if method=='D':
        from pair61 import replay
        return replay(w,p)
    if method=='V':
        from vieta61 import replay
        return replay(w,p)
    if method=='B':
        from box61 import replay
        return replay(w,p)
    from audit60 import check_one as prior
    return prior(case)
def shortest():
    groups={}
    for path in (WORK/'hits').glob('*'):
        try:
            raw=path.read_bytes();w,m,p=json.loads(raw)
        except (json.JSONDecodeError,UnicodeDecodeError):continue
        groups.setdefault(w,[]).append((len(gzip.compress(raw,1,mtime=0)),m,p))
    return groups
def main():
    groups=shortest();known,base=dataset();assert groups.keys()<=base
    from strong57 import verified
    verified(set(groups))
    ws=sorted(groups);cases=[(w,*min(groups[w],key=lambda q:q[0])[1:]) for w in ws]
    with ProcessPoolExecutor(2) as pool:
        for case,count in zip(cases,pool.map(check_one,cases)):
            print(case[0],case[1],count,flush=True)
if __name__=='__main__':main()
