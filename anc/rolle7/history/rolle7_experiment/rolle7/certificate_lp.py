"""Numerical proposals for positive integer linear identities; exact acceptance."""
from fractions import Fraction
from math import gcd,lcm
import numpy as np

class Solver:
    def __init__(self, rows, base, dimension, active_rows, verifier, seconds=5):
        import highspy
        from scipy.sparse import csr_matrix
        self.rows=rows;self.d=dimension;self.active=set(base);self.active_rows=active_rows;self.verifier=verifier;self.seconds=seconds
        ii=[];jj=[];vv=[]
        for i,row in enumerate(rows):
            for j,v in row:ii.append(i);jj.append(j);vv.append(v)
        A=csr_matrix((vv,(ii,jj)),shape=(len(rows),dimension),dtype=float);lp=highspy.HighsLp()
        lp.num_col_=dimension;lp.num_row_=len(rows);lp.col_cost_=np.zeros(dimension)
        lp.col_lower_=np.full(dimension,-np.inf);lp.col_upper_=np.full(dimension,np.inf)
        lp.row_lower_=np.array([1. if i in base else -np.inf for i in range(len(rows))]);lp.row_upper_=np.full(len(rows),np.inf)
        lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=A.indptr;lp.a_matrix_.index_=A.indices;lp.a_matrix_.value_=A.data
        h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1)
        h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.passModel(lp)
        h.setOptionValue('simplex_iteration_limit',50000);self.h=h
    def solve(self,word):
        import highspy
        from flint import fmpq_mat
        active=self.active_rows(word);changed=sorted(active^self.active)
        if changed:self.h.changeRowsBounds(len(changed),np.array(changed,dtype=np.int32),np.array([1. if i in active else -np.inf for i in changed]),np.full(len(changed),np.inf))
        self.active=active
        for attempt in range(2):
            if attempt:self.h.setBasis()
            self.h.setOptionValue('time_limit',self.h.getRunTime()+self.seconds);self.h.run();status=self.h.getModelStatus()
            if status==highspy.HighsModelStatus.kOptimal:return None,2
            if status==highspy.HighsModelStatus.kInfeasible:break
        else:return None,4
        _,has,ray=self.h.getDualRay()
        if not has:return None,4
        if sum(ray)<0:ray=-ray
        for tol in (1e-8,1e-12,0):
            support=np.flatnonzero(np.abs(ray)>tol).tolist()
            if not support or any(i not in active for i in support):continue
            mat=[[0]*len(support) for _ in range(self.d)]+[[1]*len(support)]
            for k,i in enumerate(support):
                for j,v in self.rows[i]:mat[j][k]=v
            rr,rank=fmpq_mat([row+[int(j==self.d)] for j,row in enumerate(mat)]).rref()
            if rank!=len(support):continue
            vals=[];good=True
            for j,i in enumerate(support):
                if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
                q=rr[j,len(support)];v=Fraction(int(q.p),int(q.q))
                if v<0:good=False;break
                vals.append((i,v))
            if not good:continue
            den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints));cert=[[i,v//g] for i,v in ints if v]
            try:self.verifier(word,cert)
            except ValueError:continue
            return cert,0
        return None,99
