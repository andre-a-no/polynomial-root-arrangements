"""Generate starts for strict realization from the full 28-marker relaxation."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import linprog
from scipy.optimize._highspy import _core as core
from scipy.sparse import csr_matrix
import numpy as np
from marker49 import get
import subprocess
R=Path(__file__).resolve().parent
def starts(word):
    A,E=get(word);ix=[i for i,c in enumerate(word) if c=='1']
    B=np.array([[int(a<=i<b) for i in range(27)] for a,b in zip(ix,ix[1:])]);h=B.sum(axis=0)
    # First maximize a uniform margin over all successive marker gaps.
    ineq=np.hstack((np.vstack((A,np.eye(27))),np.r_[np.zeros(len(A)),-np.ones(27)][:,None]))
    eq=np.hstack((np.vstack((E,h)),np.zeros((len(E)+1,1))))
    M=np.vstack((ineq,eq));obj=np.zeros(28);obj[-1]=-1
    lp=core.HighsLp();lp.num_col_=28;lp.num_row_=len(M);lp.col_cost_=obj;lp.col_lower_=np.zeros(28);lp.col_upper_=np.full(28,1e30)
    lp.row_lower_=[0.]*(len(M)-1)+[1.];lp.row_upper_=[1e30]*len(ineq)+[0.]*len(E)+[1.]
    s=csr_matrix(M,dtype=float);mat=lp.a_matrix_;mat.format_=core.MatrixFormat.kRowwise;mat.start_=s.indptr;mat.index_=s.indices;mat.value_=s.data
    model=core._Highs();model.setOptionValue('output_flag',False);model.setOptionValue('threads',1);model.setOptionValue('solver','simplex');model.passModel(lp);model.run()
    if model.getModelStatus()!=core.HighsModelStatus.kOptimal:return []
    initial=np.asarray(model.getSolution().col_value);out=[];rands=np.random.default_rng(int(word,7)%2**63)
    def accept(x):
        gaps=B@x[:27]
        if gaps.min()>1e-10:out.append(np.r_[0.,np.cumsum(gaps)/sum(gaps)])
    accept(initial)
    for den in (.15,.65):
        model.changeColBounds(27,max(1e-11,den*initial[-1]),1.)
        for k in range(8):
            c=B.T@rands.uniform(-1,1,5);model.changeColsCost(28,np.arange(28,dtype=np.int32),np.r_[c,0]);model.run()
            if model.getModelStatus()==core.HighsModelStatus.kOptimal:accept(np.asarray(model.getSolution().col_value))
    return sorted(set(word+' 0 critical '+' '.join(format(v,'.16g') for v in x)+' 1\n' for x in out))
def batch(arg):
    i,ws=arg;f=R/'numeric'/f'center{i}.txt'
    with f.open('w')as stream:
        for w in ws:stream.writelines(starts(w))
    subprocess.run([R/'smooth49',f,R/'numeric'/f'height_center{i}.hits'],check=True)
    subprocess.run([R/'height_root49',f,R/'numeric'/f'height_altcenter{i}.hits'],check=True)
if __name__=='__main__':
    words=(R/'base.txt').read_text().split();done=set((R/'reverse_checked/accepted.txt').read_text().split());ws=[w for w in words if w not in done]
    with ProcessPoolExecutor(5)as pool:list(pool.map(batch,[(i,ws[i::5]) for i in range(5)]))
