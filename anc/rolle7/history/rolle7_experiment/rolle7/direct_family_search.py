"""Target all derivative-root orders using seven polynomial roots directly."""
import numpy as np
from scipy.optimize import minimize,LinearConstraint
from .neighbor_search import Geometry
from .search import propose,certificate,reflected
from .witnesses import verify_witness

def optimize(word,roots,maxiter=200):
 r=np.array(roots,dtype=float);r=(r-r[0])/(r[-1]-r[0]);geom=Geometry(word);x=np.r_[r[1:-1],0.];x[-1]=min(geom.evaluate(x)[0]);A=np.zeros((4,6))
 for i in range(4):A[i,i]=-1;A[i,i+1]=1
 res=minimize(lambda x:-x[5],x,jac=lambda x:np.array([0.,0.,0.,0.,0.,-1.]),method='SLSQP',bounds=[(1e-7,1-1e-7)]*5+[(-1.,1.)],constraints=[LinearConstraint(A,1e-7,np.inf),{'type':'ineq','fun':geom.fun,'jac':geom.jac}],options={'maxiter':maxiter,'ftol':1e-12})
 final=np.r_[0.,res.x[:5],1.];margin=float(min(geom.evaluate(res.x)[0]));stats={'status':int(res.status),'success':bool(res.success),'iterations':int(res.nit),'minimum_order_gap':margin}
 if np.min(np.diff(final))<=0 or margin<=1e-10:return None,stats
 proposal=propose(np.rint(final*2**40).astype(np.int64))
 if proposal is None or proposal[0]!=min(word,word[::-1]):return None,stats
 cert=certificate(proposal)
 if cert is None:return None,stats
 verify_witness(proposal[0],cert,7);verify_witness(proposal[0][::-1],reflected(cert),7)
 return {'word':proposal[0],'certificate':cert},stats
