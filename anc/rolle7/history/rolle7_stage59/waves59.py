"""Iterate proposed and verified exclusions against the previous complete wave."""
from base59 import *
from check59 import replay
from gather59 import candidates,filterwave
from orbit59 import find,readcuts,verify
from search59 import search
from collections import Counter

def main():
    known,base=dataset();rem=base.copy();waves=[];cuts=readcuts(WORK)
    for it in range(60):
        dest=WORK/f'wave{it}';dest.mkdir(exist_ok=True)
        if it:
            data=dest/'data';data.write_text(datafile(known,rem))
            for name,modes,exe,trials in [('two','two','seek59',435),('jet','jets','seek59',100),('mix','mixed','mix59',100)]:
                search(WORK/'bin'/exe,WORK/'tails',data,WORK/(modes+'.dat'),dest/name,trials,600,594321+it,7)
            paths=[dest/name for name in ['jet','two','mix']]
        else:paths=[WORK/f for f in ['jet0','two0','mix0','alltwo0']]
        pool=candidates(paths)
        wave=filterwave(pool,known,rem)
        extra=find(known,rem,cuts);av=rem|{w[::-1] for w in rem}
        for w,(p,n) in extra.items():
            if w not in wave:
                assert n==verify(w,p,known,av)>0;wave[w]=[p,n]
        if not wave:break
        waves.append(wave);rem-=wave.keys()
        print(it+1,len(wave),Counter((p[0] if p[0]!='orbit' else 'projective' if p[2]<0 else 'root') for p,n in wave.values()),flush=True)
        (WORK/'waves.json').write_text(json.dumps(waves))
    else:raise RuntimeError('wave limit exceeded')
if __name__=='__main__':main()
