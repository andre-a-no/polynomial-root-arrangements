"""Optional rerun of search. The smaller verify53.py is sufficient to check the bounds."""
from base53 import *
from build53 import emit
from wide53 import emit_wide
import subprocess,os,argparse
def main(workers):
    if workers<1:raise ValueError('workers must be positive')
    work=P.parent/'work53';work.mkdir(exist_ok=True)
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'}
    def run(args):subprocess.run(args,env=env,check=True)
    src=work/'cross.cpp';src.write_text((S52/'cross_chart.cpp').read_text().replace('nodes>=3000','nodes>=7000'))
    run(['g++','-O3','-std=c++17',src,'-o',work/'cross_bin'])
    obj=work/'int192.o';run(['gcc','-O3','-flto','-std=gnu2x','-c',S52/'int192.c','-o',obj])
    run(['g++','-O3','-flto','-std=c++17','-I',S49,S52/'fine/grid.cpp',obj,'-o',work/'fine'])
    emit(work);emit(work,False,True);emit(work,False,False,True);emit_wide(work)
    w=str(workers)
    for script,args in [
        ('allmarkers53.py',['1050',w,'0','fiber']),('allmarkers53.py',['1300',w,'1','sec']),
        ('allmarkers53.py',['1600',w]),('project53.py',['1450',w]),
        ('search53.py',['wide4',w,'620']),('search53.py',['cross',w]),('search53.py',['fine_a',w,'1550']),
        ('positive53.py',[w]),('spectral53.py',['spectral','3979',w,'12'])]:
        run([sys.executable,P/script,*args])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--workers',type=int,default=3);main(a.parse_args().workers)
