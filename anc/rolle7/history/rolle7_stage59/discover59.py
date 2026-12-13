"""Rebuild inputs and run the certificate search from the saved predecessor."""
from base59 import *
import subprocess
from build59 import build
from two59 import make as make_two
from jet59 import make as make_three
from four59 import make as make_four
from rays59 import make as make_rays
from mixbuild59 import build as build_mixed
from search59 import search

def main():
    WORK.mkdir(exist_ok=True,parents=True);b=WORK/'bin';build(SOURCE,b)
    k,base=dataset();(WORK/'data').write_text(datafile(k,base));(WORK/'tails').write_text('\n'.join(sorted(r['tail'] for r in families()))+'\n')
    make_two(SOURCE,WORK);make_three(WORK);make_four(WORK/'four.dat');make_rays(SOURCE,WORK/'rays');build_mixed(SOURCE,b,WORK)
    for name in ['polar59','move59']:
        subprocess.run(['g++','-std=c++17','-O3','-I',b,ROOT/(name+'.cpp'),'-o',b/name],check=True)
    for name,file in [('polar59','polarwalls'),('move59','movewalls')]:
        with (WORK/'data').open()as f,(WORK/file).open('w')as g:subprocess.run([b/name,WORK/'rays'],stdin=f,stdout=g,check=True)
    for tag,exe,table,tries,cap,seed in [('two0','seek59','two',435,500,59142),('jet0','seek59','jets',100,350,59341),('mix0','mix59','mixed',120,400,591112)]:
        search(b/exe,WORK/'tails',WORK/'data',WORK/(table+'.dat'),WORK/tag,tries,cap,seed,6)
    from waves59 import main as waves
    waves()
if __name__=='__main__':main()
