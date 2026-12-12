from launch import *
def claims(mode,rev):
    by={key(w,rev)[:3]:w for w in base()}
    ds=set()
    for f in (P/mode).glob('*.proof'):
        with f.open() as stream:
            for ln in stream:
                cols=ln.split()
                if len(cols[0])==15:
                    t,q,p,n=cols;ds.add(by[(t,int(q),int(p))])
    return ds
if __name__=='__main__':
    A=claims('reflect',True);B=claims('fresh',False)
    print(len(A),len(B),flush=True)
    old=set(lines(S50/'runs/chart.targets.gz'))
    go('fresh_reverse',[w for w in base() if w not in A|B|old],True,'chart',34000,50,5)
