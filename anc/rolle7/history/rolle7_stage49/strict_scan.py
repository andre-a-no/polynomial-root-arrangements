from lp49 import matrices
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from concurrent.futures import ProcessPoolExecutor
P=Path(__file__).resolve().parent
def check(w):
 A,E=matrices(w)
 res=linprog(np.zeros(27),A_ub=-A,b_ub=np.zeros(len(A)),A_eq=E,b_eq=np.zeros(len(E)),bounds=(1,None),method='highs')
 return w if res.status==2 else None
if __name__=='__main__':
 with ProcessPoolExecutor(4) as pool, (P/'strict_hits.txt').open('w') as f:
    for w in pool.map(check,(P/'base.txt').read_text().split(),chunksize=12):
        if w: print(w,file=f,flush=True)
