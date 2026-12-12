from base51 import *
import subprocess
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
if __name__=='__main__':
    out=P/'numeric';out.mkdir(exist_ok=True)
    words=set(base())
    rows=[s for s in lines(S50/'numeric/shape.starts.gz') if s.split()[0] in words]
    src=(S50/'witness50.cpp').read_text().replace('gen(500123)','gen(511821)').replace('j<68','j<230').replace('T step=.16','T step=.045').replace('iter<18','iter<28').replace('1e-17L,src','1e-18L,src')
    (P/'positive51.cpp').write_text(src)
    subprocess.run(['g++','-O3','-std=c++17','-I',str(S49),str(P/'positive51.cpp'),'-o',str(P/'positive')],check=True)
    def job(j):
        f=out/f'{j}.starts';f.write_text('\n'.join(rows[j::4])+'\n')
        subprocess.run([P/'positive',f,f.with_suffix('.hits')],check=True)
    with ThreadPoolExecutor(4)as pool:list(pool.map(job,range(4)))
    print('positive starts',len(rows))
