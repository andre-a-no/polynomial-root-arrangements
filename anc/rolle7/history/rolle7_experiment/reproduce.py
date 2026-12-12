"""Reproduce searches (optional). Exact audit is python -m rolle7.audit."""
import os,subprocess,sys
from pathlib import Path

def main():
    root=Path(__file__).resolve().parent
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def run(*args):subprocess.run([sys.executable,*args],cwd=root,env=env,check=True)
    run('-m','rolle7.enumerate')
    run('-m','rolle7.search','--samples','250000','--seed','17112026')
    run('-m','rolle7.search','--samples','2000000','--seed','17112027')
    run('-m','rolle7.fibers');run('-m','rolle7.distant_root')
    workers=[]
    for i in range(8):
        log=open(root/'results'/f'linear_worker_{i}.log','w')
        workers.append(subprocess.Popen([sys.executable,'-m','rolle7.linear','--start',str(i),'--stride','8','--limit','1000000'],cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT))
    codes=[p.wait() for p in workers]
    if any(codes):raise RuntimeError('Linear search did not finish')
    run('-m','rolle7.audit');run('-m','unittest','test_core','-v')

if __name__=='__main__':main()
