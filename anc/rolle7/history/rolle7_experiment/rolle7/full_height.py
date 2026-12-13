"""The sextic primitive interval method with all 21 derivative markers.

Numerical optimization proposes a shape. Only integer sign-change witnesses
can establish a degree-seven word. Failure of optimization excludes nothing.
"""
import numpy as np
from .words import derivative_word

def signs(word):
    return np.array([(-1)**word[i+1:].count('0') for i,c in enumerate(word) if c!='0'])

class Shape:
    def __init__(self,word):
        self.word=word;self.tail=derivative_word(word);self.signs=signs(word)
        offsets=np.cumsum([0,6,5,4,3,2]);counts=[0]*6;self.order=[]
        for c in self.tail:
            j=int(c);self.order.append(offsets[j]+counts[j]);counts[j]+=1
        self.order=np.array(self.order);self.last=None

    def evaluate(self,inner):
        if self.last is not None and np.array_equal(inner,self.last):return self.cached
        roots=np.r_[-1.,inner,1.];Q=np.poly(roots);F=np.polyint(Q)
        quotients=[np.poly(np.delete(roots,k)) for k in range(1,5)]
        nodes=list(roots);jac=[np.zeros(4)]+list(np.eye(4))+[np.zeros(4)]
        for j in range(1,6):
            z=np.roots(np.polyder(Q,j))
            if max(abs(z.imag))>1e-7:raise ValueError('Numerical derivative root failure')
            z=np.sort(z.real);den=np.polyval(np.polyder(Q,j+1),z)
            if np.min(abs(den))<1e-25:raise ValueError('Ill-conditioned derivative roots')
            J=np.array([np.polyval(np.polyder(q,j),z)/den for q in quotients]).T
            nodes.extend(z);jac.extend(J)
        nodes=np.array(nodes)[self.order];J=np.array(jac)[self.order]
        H=np.polyval(F,nodes)
        dH=-np.array([np.polyval(np.polyint(q),nodes) for q in quotients]).T+np.polyval(Q,nodes)[:,None]*J
        if not np.all(np.isfinite(dH)):raise ValueError('Nonfinite derivative')
        self.last=inner.copy();self.cached=(nodes,J,H,dH);return self.cached

    def interval(self,inner):
        nodes,J,H,dH=self.evaluate(inner)
        return max(-H[self.signs==1]),min(-H[self.signs==-1])

def optimize(word,seed,maxiter=120,critical_only=False):
    from scipy.optimize import minimize,LinearConstraint
    shape=Shape(word);inner=np.asarray(seed)[1:-1].copy();nodes,J,H,dH=shape.evaluate(inner)
    height_scale=1/max(np.ptp(H),1e-8)
    mask=np.array([c=='0' for c in shape.tail]) if critical_only else np.ones(21,dtype=bool)
    z=shape.signs[mask];L=max(-H[mask][z==1]);U=min(-H[mask][z==-1]);constant=(L+U)/2
    initial=min(np.min(np.diff(nodes)),np.min(z*(H[mask]+constant)*height_scale))
    x0=np.r_[inner,constant*height_scale,initial]
    def constraints(x):
        nodes,J,H,dH=shape.evaluate(x[:4])
        return np.r_[np.diff(nodes)-x[5],z*(H[mask]*height_scale+x[4])-x[5]]
    def jacobian(x):
        nodes,J,H,dH=shape.evaluate(x[:4])
        return np.vstack((np.column_stack((np.diff(J,axis=0),np.zeros(20),-np.ones(20))),
                          np.column_stack((z[:,None]*dH[mask]*height_scale,z,-np.ones(len(z))))))
    A=np.zeros((3,6))
    for i in range(3):A[i,i]=-1;A[i,i+1]=1
    result=minimize(lambda x:-x[5],x0,jac=lambda x:np.array([0.,0.,0.,0.,0.,-1.]),method='SLSQP',
       bounds=[(-1+1e-8,1-1e-8)]*4+[(None,None),(-10.,1.)],
       constraints=[LinearConstraint(A,1e-8,np.inf),{'type':'ineq','fun':constraints,'jac':jacobian}],
       options={'maxiter':maxiter,'ftol':1e-11})
    nodes,J,H,dH=shape.evaluate(result.x[:4]);L=max(-H[mask][z==1]);U=min(-H[mask][z==-1])
    actual_margin=min(float(np.min(np.diff(nodes))),float((U-L)*height_scale/2))
    return np.r_[-1.,result.x[:4],1.],{'optimizer_success':bool(result.success),'iterations':int(result.nit),
          'scaled_margin':actual_margin,'height_gap':float(U-L),'status':int(result.status)}

def certify_shape(word,roots,bits=36):
    """Rationalize Q, then choose C using high precision; verify over integers.

    The high-precision bisections are proposals only. The returned certificate
    is accepted by the same integer checker as every earlier realization.
    """
    import mpmath as mp
    from .witnesses import from_integer_roots,differentiate,verify_witness
    from .search import reflected
    N=2**bits;rr=[int(round(float(r)*N)) for r in roots]
    if any(a>=b for a,b in zip(rr,rr[1:])):return None
    Q=from_integer_roots(rr);P=[420*c//(7-i) for i,c in enumerate(Q)]+[0]
    assert all(420*c%(7-i)==0 for i,c in enumerate(Q))
    with mp.workdps(100):
        def bisect(poly,a,b):
            a=mp.mpf(a);b=mp.mpf(b);fa=mp.polyval(poly,a);fb=mp.polyval(poly,b)
            if fa*fb>=0:raise ValueError('No high-precision sign bracket')
            for _ in range(250):
                c=(a+b)/2;fc=mp.polyval(poly,c)
                if fc==0:return c
                if (fa>0)==(fc>0):a=c;fa=fc
                else:b=c
            return (a+b)/2
        previous=[mp.mpf(r) for r in rr];markers=[(r,1) for r in previous];D=Q
        for j in range(1,6):
            D=differentiate(D);previous=[bisect(D,a,b) for a,b in zip(previous,previous[1:])]
            markers.extend((r,j+1) for r in previous)
        markers.sort()
        if ''.join(str(j-1) for r,j in markers)!=derivative_word(word):return None
        values=[mp.polyval(P,t) for t,j in markers];z=signs(word)
        L=max(-v for v,s in zip(values,z) if s==1);U=min(-v for v,s in zip(values,z) if s==-1)
        C=int(mp.nint((L+U)/2))
        if not L<C<U:return None
        P[-1]=C;span=rr[-1]-rr[0];left=mp.mpf(rr[0]-span);right=mp.mpf(rr[-1]+span)
        while mp.polyval(P,left)>=0:left-=span;span*=2
        span=rr[-1]-rr[0]
        while mp.polyval(P,right)<=0:right+=span;span*=2
        boundaries=[left]+[mp.mpf(r) for r in rr]+[right]
        zeros=[bisect(P,a,b) for a,b in zip(boundaries,boundaries[1:])]
        allnodes=sorted(markers+[(r,0) for r in zeros]);actual=''.join(str(j) for r,j in allnodes)
        if actual!=word:return None
        den=2**64;xs=[r for r,j in allnodes]
        ends=[int(mp.floor((xs[0]-1)*den))]+[int(mp.floor((a+b)*den/2)) for a,b in zip(xs,xs[1:])]+[int(mp.ceil((xs[-1]+1)*den))]
        cert={'coefficients':P,'denominator':den,'boundaries':ends}
        verify_witness(word,cert,7)
        if word>word[::-1]:word=word[::-1];cert=reflected(cert)
        verify_witness(word,cert,7);verify_witness(word[::-1],reflected(cert),7)
        return {'word':word,'certificate':cert}


def fibre_candidates(roots):
    from .words import validate_word
    roots=np.asarray(roots)
    if np.min(np.diff(roots))<=0:return []
    Q=np.poly(roots);F=np.polyint(Q);critical=np.polyval(F,roots);L=max(-critical[::2]);U=min(-critical[1::2])
    if L>=U:return []
    markers=[(float(r),1) for r in roots]
    for j in range(1,6):
        z=np.roots(np.polyder(Q,j))
        if max(abs(z.imag))>1e-7:return []
        markers.extend((float(t.real),j+1) for t in z)
    markers.sort();heights=np.polyval(F,[t for t,j in markers]);levels=sorted(set([L,U]+[-h for h in heights if L<-h<U]));words=set()
    for a,b in zip(levels,levels[1:]):
        C=(a+b)/2;z=np.sign(heights+C)
        if np.any(z==0):continue
        word='';previous=-1
        for sign,(t,j) in zip(z,markers):
            if sign!=previous:word+='0'
            word+=str(j);previous=sign
        if previous<0:word+='0'
        try:validate_word(word,7)
        except ValueError:continue
        words.add(word)
    return sorted(words)
