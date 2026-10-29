"""Continuously active, signal-coupled intracellular regulatory comparator.

Dimensionless adaptation of the molecular circuit in Saiz et al. 2020,
Appendix A1-A3, https://doi.org/10.7554/eLife.56079. No fate locking.
"""
import numpy as np
from scipy.optimize import brentq


def reception(conductance, mode, self_weight):
    g=np.asarray(conductance,float); n=len(g)
    if g.shape!=(n,n) or not np.isfinite(g).all() or np.any(g<0) or self_weight<=0:
        raise ValueError('Invalid sensing graph')
    if mode=='global': return np.full((n,n),1/n)
    if mode=='self': return np.eye(n)
    if mode!='contact': raise ValueError('Unknown reception mode')
    w=g.copy();np.fill_diagonal(w,self_weight)
    return w/w.sum(1)[:,None]


class RegulatoryNetwork:
    def __init__(self,weights,alpha=10.,K=.9,tau_g=.1,tau_f=.1,signal=None):
        self.w=np.asarray(weights,float); self.n=len(self.w)
        if self.w.shape!=(self.n,self.n) or np.any(self.w<0) or not np.isfinite(self.w).all():
            raise ValueError('Invalid reception kernel')
        if not np.allclose(self.w.sum(1),1,atol=1e-12,rtol=0):
            raise ValueError('Reception must preserve uniform exposure')
        if not all(np.isfinite(x) and x>0 for x in [alpha,K,tau_g,tau_f]):
            raise ValueError('Positive finite coefficients required')
        self.alpha,self.K,self.tau_g,self.tau_f=alpha,K,tau_g,tau_f
        self.signal=None if signal is None else np.asarray(signal,float)
        if self.signal is not None and (self.signal.shape!=(self.n,) or not np.isfinite(self.signal).all() or np.any(self.signal<=0)):
            raise ValueError('Positive fixed input per cell required')

    def rhs(self,state):
        N,G,F=np.asarray(state).reshape(3,self.n)
        S=self.w@F if self.signal is None else self.signal
        z=S*G/self.K**2
        return np.r_[self.alpha/(1+z*z)-N,(S/(1+N*N)-G)/self.tau_g,(N-F)/self.tau_f]

    def jacobian(self,state):
        N,G,F=np.asarray(state).reshape(3,self.n)
        S=self.w@F if self.signal is None else self.signal
        w=self.w if self.signal is None else np.zeros_like(self.w)
        z=S*G/self.K**2; slope=-2*self.alpha*z/(1+z*z)**2/self.K**2
        eye=np.eye(self.n);zero=np.zeros_like(eye)
        return np.block([[-eye,np.diag(slope*S),np.diag(slope*G)@w],
                         [np.diag(-2*S*N/(1+N*N)**2/self.tau_g),-eye/self.tau_g,
                          np.diag(1/(1+N*N)/self.tau_g)@w],
                         [eye/self.tau_f,zero,-eye/self.tau_f]])

    def reduced_rhs(self,N):
        N=np.asarray(N);S=self.w@N;h=(1+N*N)**2
        return self.alpha*h/(h+(S/self.K)**4)-N

    def uniform(self):
        x=brentq(lambda x:self.alpha/(1+(x*x/(self.K**2*(1+x*x)))**2)-x,1e-12,self.alpha)
        return np.r_[np.full(self.n,x),np.full(self.n,x/(1+x*x)),np.full(self.n,x)]

    def classify(self,state,threshold=(.2,.8)):
        y=np.asarray(state);N=y[..., :self.n];G=y[...,self.n:2*self.n]
        xm=self.alpha/(1+(2*self.K)**-4);gstar=self.uniform()[self.n]
        lo,hi=threshold
        if not 0<lo<hi<1:raise ValueError('Ordered observation thresholds required')
        return np.where((N>hi*xm)&(G<gstar),1,np.where((N<lo*xm)&(G>gstar),-1,0))

    def progenitors(self,state):
        N,G,F=np.asarray(state).reshape(3,self.n)
        xm=self.alpha/(1+(2*self.K)**-4);gstar=self.uniform()[self.n]
        return (N>=.2*xm)&(N<=.8*xm)&(G>=.5*gstar)

    def endpoint(self,state):
        eig=np.linalg.eigvals(self.jacobian(state))
        return dict(residual=float(np.max(abs(self.rhs(state)))),growth=float(eig.real.max()),
                    N_log_sd=float(np.std(np.log(np.asarray(state)[:self.n]))))
