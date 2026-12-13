"""Normalized primal of the second-moment relaxation, with exact dual recovery.

The numerical LP only proposes certificates. Every exclusion is checked by
quadratic.verify, which does not use floating-point arithmetic.
"""
from fractions import Fraction
from math import gcd, lcm
import numpy as np
from .quadratic import Solver as DualSolver, ordering, verify


class Solver(DualSolver):
    def __init__(self, n=7):
        super().__init__(n)
        self.gi=np.array([i for i,j in self.gp]);self.gj=np.array([j for i,j in self.gp])
        self.q=np.zeros(len(self.ii),dtype=np.int64);self.q[-1]=1
        self.gp_index={pair:i for i,pair in enumerate(self.gp)}

    def solve(self, word, allowed_gaps=None):
        if allowed_gaps is not None:return super().solve(word,allowed_gaps)
        from scipy.optimize import linprog
        from scipy.sparse import csr_matrix, hstack
        from flint import fmpq_mat
        order=ordering(word,self.n);G=self.V[order[1:]]-self.V[order[:-1]];ng=len(G)
        a=np.vstack((G[self.gi],np.repeat(self.B,ng,axis=0)))
        b=np.vstack((G[self.gj],np.tile(G,(len(self.B),1))))
        P=a[:,self.ii]*b[:,self.jj]+a[:,self.jj]*b[:,self.ii];P[:,self.diag]//=2
        ne=len(self.E);nm=len(self.q)
        Aeq=np.column_stack((np.vstack((self.E,self.q)),np.zeros(ne+1,dtype=np.int64)))
        r=linprog(np.r_[np.zeros(nm),-1.],A_ub=hstack((-csr_matrix(P),np.ones((len(P),1))),format='csc'),
                  b_ub=np.zeros(len(P)),A_eq=Aeq,b_eq=np.r_[np.zeros(ne),1.],
                  bounds=[(None,None)]*(nm+1),method='highs',options={'threads':1})
        if not r.success:
            # A numerical failure is not an exclusion; the original dual is a fallback.
            return super().solve(word)
        if r.x[-1]>1e-8:return None,2
        approx=np.r_[-r.eqlin.marginals[:ne],-r.ineqlin.marginals,r.eqlin.marginals[-1]]
        for tol in (1e-8,1e-12,0):
            support=np.flatnonzero(np.abs(approx)>tol).tolist()
            columns=[]
            for i in support:
                columns.append(self.E[i] if i<ne else (-P[i-ne] if i<ne+len(P) else -self.q))
            A=np.vstack((np.array(columns).T,[int(ne<=i<ne+len(P)) for i in support]))
            rhs=np.r_[np.zeros(nm,dtype=np.int64),1]
            reduced,rank=fmpq_mat(np.column_stack((A,rhs)).tolist()).rref()
            if rank!=len(support):continue
            values=[];good=True
            for j,i in enumerate(support):
                if any(reduced[j,k]!=int(j==k) for k in range(len(support))):good=False;break
                q=reduced[j,len(support)];v=Fraction(int(q.p),int(q.q))
                if i>=ne and v<0:good=False;break
                values.append((i,v))
            if not good:continue
            den=lcm(*(v.denominator for i,v in values));ints=[(i,int(v*den)) for i,v in values]
            g=gcd(*(v for i,v in ints));ints=[(i,v//g) for i,v in ints]
            pos={i-ne:v for i,v in ints if ne<=i<ne+len(P) and v}
            lam=next((v for i,v in ints if i==ne+len(P)),0)
            if lam:
                center=order.index(len(order)-1);upper=order.index(len(order)-2)
                if not center<upper:raise ValueError('Quadratic root orientation')
                for i in range(center,upper):
                    for j in range(i,upper):
                        k=self.gp_index[i,j];pos[k]=pos.get(k,0)+lam*(1 if i==j else 2)
            cert={'equalities':[[i,v] for i,v in ints if i<ne and v],
                  'positive':[[i,v] for i,v in sorted(pos.items()) if v]}
            try:edges=verify(word,cert,self.n)
            except ValueError:continue
            return {'certificate':cert,'edges':edges},0
        return super().solve(word)
