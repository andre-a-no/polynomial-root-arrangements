"""Re-run the stage-54 search with the published target budgets."""
from pathlib import Path
import argparse,subprocess,sys,os
def run(workers):
    folder=Path(__file__).resolve().parent
    (folder.parent/'work54').mkdir(exist_ok=True)
    jobs=[['search54.py','cross',workers,3908],['search54.py','fine',workers,1150],
          ['couple54.py','joint',1250,workers,9],['back54.py','back',1550,workers,12],
          ['back54.py','backfine',820,workers,14],['levels54.py',1100,workers],
          ['dbm54.py','dbm',2600,workers],['adaptive54.py',700,workers],
          ['spacing54.py',3908,workers],['twopoint54.py',3908,workers],['fiber54.py',2400,workers],['variance54.py',470,workers],
          ['positive54.py','catalog',workers],['positive54.py','cell',workers]]
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    for script,*args in jobs:subprocess.run([sys.executable,folder/script,*map(str,args)],env=env,check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=4);run(p.parse_args().workers)
