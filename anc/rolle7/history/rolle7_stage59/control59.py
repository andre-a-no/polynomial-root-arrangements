"""Withhold known witness orbits and search for false exclusions."""
from base59 import *
from search59 import search
from orbit59 import readcuts,reach
import subprocess,tempfile,shutil
from collections import Counter

def select(known,rem):
    one={min(w,w[::-1]) for w in known}
    tails={r['tail'] for r in families()}
    near=set()
    for w in rem:
        for i in range(27):
            if abs(int(w[i])-int(w[i+1]))<2:continue
            u=w[:i]+w[i+1]+w[i]+w[i+2:]
            if u in known:near.add(min(u,u[::-1]))
    end={w for w in one if any(s.startswith('0123456') and s[7:] in tails for s in (w,w[::-1]))}
    order=lambda w:hashlib.sha256(('stage59'+w).encode()).digest()
    chosen=set(sorted(end,key=order)[:64])
    chosen.update(sorted(near-chosen,key=order)[:64])
    chosen.update(sorted(one-chosen,key=order)[:128])
    assert len(chosen)==256
    return chosen

def check(work=None):
    k,base=dataset();xs=select(k,base);known=k-xs-{w[::-1] for w in xs};remaining=base|xs;full=remaining|{w[::-1] for w in remaining}
    with tempfile.TemporaryDirectory() as tmp:
        dest=Path(tmp);w=work or dest;b=w/'bin'
        if work is None:
            from build59 import build
            from two59 import make as make_two
            from jet59 import make as make_three
            from four59 import make as make_four
            from rays59 import make as make_rays
            build(SOURCE,b);make_two(SOURCE,w);make_three(w);make_four(w/'four.dat');make_rays(SOURCE,w/'rays')
            (w/'tails').write_text('\n'.join(r['tail'] for r in families())+'\n')
            for n in ('polar59','move59'):
                subprocess.run(['g++','-std=c++17','-O3','-I',b,ROOT/(n+'.cpp'),'-o',b/n],check=True)
        data=dest/'control_data';data.write_text(datafile(known,remaining)+'\n'.join(sorted(xs))+'\n')
        for name,trials in [('two',435),('jets',100),('four',40)]:
            search(b/'seek59',w/'tails',data,w/(name+'.dat'),dest/name,trials,500,594113,4,True)
            assert all(not f.read_bytes() for f in (dest/name).glob('*.log')),name
        for n,target in [('polar59','polarwalls'),('move59','movewalls')]:
            with data.open() as f,(dest/target).open('w')as g:subprocess.run([b/n,w/'rays'],stdin=f,stdout=g,check=True)
        cuts=readcuts(dest)
        for word in sorted(xs):
            for s in (word,word[::-1]):
                for r in range(-1,7):
                    size,_=reach(s,r,known,full,cuts)
                    assert size==0,(s,r,size)
    return dict(held_out_canonical=256,chosen_first_by_degree_six_endpoint=64,chosen_next_by_adjacency=64,chosen_from_remainder=128,false_exclusions=0,methods=['two_mark','three_mark','four_mark','projective','one_moving_root'])
if __name__=='__main__':print(json.dumps(check(WORK if '--working' in sys.argv else None)),flush=True)
