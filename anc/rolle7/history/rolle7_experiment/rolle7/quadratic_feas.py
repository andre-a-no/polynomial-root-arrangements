"""Primal feasibility and exact Farkas rays for the quadratic relaxation."""
import numpy as np
from fractions import Fraction
from math import gcd,lcm
from .quadratic import Solver as BaseSolver,ordering,verify

class Solver(BaseSolver):
    def __init__(self,n=7,warm=True,seconds=3.0):
        import highspy
        super().__init__(n);self.seconds=seconds;self.gi=np.array([i for i,j in self.gp]);self.gj=np.array([j for i,j in self.gp]);self.warm=warm;self.basis=None
        self.h=highspy.Highs();self.h.setOptionValue('output_flag',False);self.h.setOptionValue('threads',1)
        self.h.setOptionValue('presolve','off');self.h.setOptionValue('solver','simplex')
        self.h.setOptionValue('time_limit',self.seconds);self.h.setOptionValue('simplex_iteration_limit',20000)

    def solve(self,word,allowed_gaps=None):
        if allowed_gaps is not None:return super().solve(word,allowed_gaps)
        import highspy
        from scipy.sparse import csr_matrix
        from flint import fmpq_mat
        order=ordering(word,self.n);G=self.V[order[1:]]-self.V[order[:-1]];ng=len(G)
        a=np.vstack((G[self.gi],np.repeat(self.B,ng,axis=0)))
        b=np.vstack((G[self.gj],np.tile(G,(len(self.B),1))))
        P=a[:,self.ii]*b[:,self.jj]+a[:,self.jj]*b[:,self.ii];P[:,self.diag]//=2
        ne=len(self.E);A=csr_matrix(np.vstack((self.E,P)));lp=highspy.HighsLp()
        lp.num_col_=A.shape[1];lp.num_row_=A.shape[0];lp.col_cost_=np.zeros(A.shape[1]);lp.col_lower_=np.full(A.shape[1],-np.inf);lp.col_upper_=np.full(A.shape[1],np.inf)
        lp.row_lower_=np.r_[np.zeros(ne),np.ones(len(P))];lp.row_upper_=np.r_[np.zeros(ne),np.full(len(P),np.inf)]
        lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=A.indptr;lp.a_matrix_.index_=A.indices;lp.a_matrix_.value_=A.data.astype(float)
        self.h.passModel(lp)
        if self.warm and self.basis is not None:self.h.setBasis(self.basis)
        self.h.setOptionValue('time_limit',self.h.getRunTime()+self.seconds)
        self.h.run();status=self.h.getModelStatus();self.basis=self.h.getBasis()
        if status==highspy.HighsModelStatus.kOptimal:return None,2
        if status!=highspy.HighsModelStatus.kInfeasible:return super().solve(word)
        _,has,ray=self.h.getDualRay()
        if not has:return super().solve(word)
        if sum(ray[ne:])<0:ray=-ray
        weights=np.r_[-ray[:ne],ray[ne:]]
        for tol in (1e-8,1e-12,0):
            support=np.flatnonzero(np.abs(weights)>tol).tolist()
            cols=[self.E[i] if i<ne else -P[i-ne] for i in support]
            mat=np.vstack((np.array(cols).T,[int(i>=ne) for i in support]));rhs=np.r_[np.zeros(len(self.ii),dtype=np.int64),1]
            rr,rank=fmpq_mat(np.column_stack((mat,rhs)).tolist()).rref()
            if rank!=len(support):continue
            vals=[];good=True
            for j,i in enumerate(support):
                if any(rr[j,k]!=int(j==k) for k in range(len(support))):good=False;break
                q=rr[j,len(support)];v=Fraction(int(q.p),int(q.q))
                if i>=ne and v<0:good=False;break
                vals.append((i,v))
            if not good:continue
            den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints))
            cert={'equalities':[[i,v//g] for i,v in ints if i<ne and v],
                  'positive':[[i-ne,v//g] for i,v in ints if i>=ne and v]}
            try:edges=verify(word,cert,self.n)
            except ValueError:continue
            return {'certificate':cert,'edges':edges},0
        return super().solve(word)
