"""Warm-started fixed-matrix search for exact quadratic certificates."""
from fractions import Fraction
from math import gcd,lcm
from itertools import combinations_with_replacement
import numpy as np
from .quadratic import Solver as BaseSolver,ordering,verify

class Solver(BaseSolver):
    def __init__(self,edges,n=7):
        import highspy
        from scipy.sparse import csr_matrix,vstack,hstack
        super().__init__(n);self.edges=sorted(set(map(tuple,edges)));self.edgeindex={e:i for i,e in enumerate(self.edges)}
        self.H=len(self.edges);self.globalpairs=list(combinations_with_replacement(range(self.H),2))
        self.globalindex={p:i for i,p in enumerate(self.globalpairs)};self.ngp=len(self.globalpairs)
        G=np.array([self.V[b]-self.V[a] for a,b in self.edges]);self.allG=G
        aa=np.vstack((G[[i for i,j in self.globalpairs]],np.repeat(self.B,self.H,axis=0)))
        bb=np.vstack((G[[j for i,j in self.globalpairs]],np.tile(G,(len(self.B),1))))
        P=aa[:,self.ii]*bb[:,self.jj]+aa[:,self.jj]*bb[:,self.ii];P[:,self.diag]//=2
        self.P=P;self.ne=len(self.E);self.q=np.zeros(len(self.ii),dtype=np.int64);self.q[-1]=1
        self.localindex={p:i for i,p in enumerate(self.gp)};self.offset=self.ne+1
        Ae=np.column_stack((np.vstack((self.E,self.q)),np.zeros(self.offset,dtype=np.int64)))
        A=vstack((csr_matrix(Ae),hstack((csr_matrix(P),-np.ones((len(P),1))))),format='csr')
        self.rowlo=np.r_[np.zeros(self.ne),1.,np.full(len(P),-np.inf)]
        self.rowhi=np.r_[np.zeros(self.ne),1.,np.full(len(P),np.inf)]
        lp=highspy.HighsLp();lp.num_col_=A.shape[1];lp.num_row_=A.shape[0]
        lp.col_cost_=np.r_[np.zeros(len(self.q)),-1.];lp.col_lower_=np.full(A.shape[1],-np.inf);lp.col_upper_=np.full(A.shape[1],np.inf)
        lp.row_lower_=self.rowlo;lp.row_upper_=self.rowhi
        lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=A.indptr;lp.a_matrix_.index_=A.indices;lp.a_matrix_.value_=A.data.astype(float)
        self.h=highspy.Highs();self.h.setOptionValue('output_flag',False);self.h.setOptionValue('threads',1)
        self.h.setOptionValue('presolve','off');self.h.setOptionValue('solver','simplex');self.h.passModel(lp)
        self.active=set();self.lastinfo={}

    def solve(self,word,allowed_gaps=None):
        import highspy
        from flint import fmpq_mat
        if allowed_gaps is not None:return super().solve(word,allowed_gaps)
        order=ordering(word,self.n);ids=[self.edgeindex[a,b] for a,b in zip(order,order[1:])];ng=len(ids)
        mapping={self.globalindex[tuple(sorted((ids[i],ids[j])))]:k for k,(i,j) in enumerate(self.gp)}
        mapping.update({self.ngp+i*self.H+e:len(self.gp)+i*ng+j for i in range(len(self.B)) for j,e in enumerate(ids)})
        active=set(mapping);off=self.active-active;on=active-self.active;changed=sorted(off|on)
        if changed:
            ind=np.array(changed,dtype=np.int32)+self.offset;lo=np.array([0. if i in active else -np.inf for i in changed]);hi=np.full(len(changed),np.inf)
            self.h.changeRowsBounds(len(changed),ind,lo,hi)
        self.active=active;self.h.run();status=self.h.getModelStatus()
        if status!=highspy.HighsModelStatus.kOptimal:
            self.h.setBasis();self.h.run();status=self.h.getModelStatus()
            if status!=highspy.HighsModelStatus.kOptimal:return super().solve(word)
        sol=self.h.getSolution();eps=sol.col_value[-1];self.lastinfo={'epsilon':eps,'iterations':self.h.getInfo().simplex_iteration_count}
        if eps>1e-8:return None,2
        weights=np.r_[-np.array(sol.row_dual[:self.ne]),np.array(sol.row_dual[self.offset:]),sol.row_dual[self.ne]]
        for tol in (1e-8,1e-12,0):
            support=np.flatnonzero(np.abs(weights)>tol).tolist();cols=[]
            for i in support:cols.append(self.E[i] if i<self.ne else (-self.P[i-self.ne] if i<self.ne+len(self.P) else -self.q))
            A=np.vstack((np.array(cols).T,[int(self.ne<=i<self.ne+len(self.P)) for i in support]))
            rhs=np.r_[np.zeros(len(self.q),dtype=np.int64),1]
            reduced,rank=fmpq_mat(np.column_stack((A,rhs)).tolist()).rref()
            if rank!=len(support):continue
            vals=[];good=True
            for j,i in enumerate(support):
                if any(reduced[j,k]!=int(j==k) for k in range(len(support))):good=False;break
                q=reduced[j,len(support)];v=Fraction(int(q.p),int(q.q))
                if i>=self.ne and v<0:good=False;break
                vals.append((i,v))
            if not good:continue
            den=lcm(*(v.denominator for i,v in vals));ints=[(i,int(v*den)) for i,v in vals];g=gcd(*(v for i,v in ints));ints=[(i,v//g) for i,v in ints]
            pos={};bad=False
            for i,v in ints:
                if not v or i<self.ne or i==self.ne+len(self.P):continue
                idx=i-self.ne
                if idx not in mapping:bad=True;break
                pos[mapping[idx]]=pos.get(mapping[idx],0)+v
            if bad:continue
            lam=next((v for i,v in ints if i==self.ne+len(self.P)),0)
            if lam:
                center=order.index(len(order)-1);upper=order.index(len(order)-2)
                if center>=upper:raise ValueError('Quadratic root orientation')
                for i in range(center,upper):
                    for j in range(i,upper):
                        k=self.localindex[i,j];pos[k]=pos.get(k,0)+lam*(1 if i==j else 2)
            cert={'equalities':[[i,v] for i,v in ints if i<self.ne and v],
                  'positive':[[i,v] for i,v in sorted(pos.items()) if v]}
            try:edges=verify(word,cert,self.n)
            except ValueError:continue
            return {'certificate':cert,'edges':edges},0
        return super().solve(word)
