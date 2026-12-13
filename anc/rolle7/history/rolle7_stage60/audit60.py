from base60 import *
from concurrent.futures import ProcessPoolExecutor
def check_one(case):
    w,method,p=case
    if method=='G':
        from grid60 import verify
        return verify(w,p)
    if method=='n':
        from moments60 import verify
        return verify(w,p)
    from verify57 import runone
    assert method in ('i','y','m')
    return runone(case)
def shortest():
    groups={}
    for path in WORK.glob('*.hit'):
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
