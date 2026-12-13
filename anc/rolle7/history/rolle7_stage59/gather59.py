from base59 import WORK,dataset
from check59 import replay
from collections import Counter
import json

def candidates(folders):
    t=json.loads((WORK/'two.json').read_text())
    out={}
    for folder in folders:
        for path in sorted(folder.glob('*.log')):
            for line in path.read_text().splitlines():
                row=line.split();w,name=row[:2]
                if name.startswith('H'):
                    mixed=folder.name.startswith('mix')
                    z,g,mode=t[name];p=['mixed' if mixed else 'two',z,g,list(map(int,row[4 if mixed else 3:]))]
                else:
                    g=1 if name[-1]=='p' else -1
                    p=['jet',[int(s)+1 for s in name[:-1]],g,list(map(int,row[3:]))]
                out.setdefault(w,[]).append(p)
    return out

def filterwave(pool,k,rem):
    wave={};av=rem|{w[::-1] for w in rem}
    for w,l in sorted(pool.items()):
        if w not in rem:continue
        for p in l:
            n=replay(w,p,k,av)
            if n>0:
                wave[w]=[p,n];break
    return wave

if __name__=='__main__':
    k,rem=dataset()
    wave=filterwave(candidates([WORK/f for f in ['jet0','two0','mix0','alltwo0']]),k,rem)
    print(len(wave),Counter(p[0] for p,n in wave.values()),flush=True)
    (WORK/'wave0.json').write_text(json.dumps(wave))
