"""Flat two-cell interface energies and overlap at the ON coefficients. An idealized calculation.

Exploratory and post hoc; not a registered analysis. Reads saved data only.
"""
import numpy as np
from scipy.optimize import minimize
eps=.085
def q(p):return p*p*(1-p)**2
def pair(A,ga,gb,R=3.,L=1.2,n=1201):
    x=np.linspace(-L,L,n);dx=x[1]-x[0]
    def E(y):
        a=np.r_[1,y[:n-2],0];b=np.r_[0,y[n-2:],1]
        return ((ga*.5*eps*eps*(np.diff(a)/dx)**2).sum()+ga*q(a).sum()+(gb*.5*eps*eps*(np.diff(b)/dx)**2).sum()+gb*q(b).sum()+.5*R*(a*a*b*b).sum()-A*(q(a)*q(b)).sum())*dx
    def grad(y):
        a=np.r_[1,y[:n-2],0];b=np.r_[0,y[n-2:],1];la=np.zeros(n);lb=np.zeros(n)
        la[1:-1]=(a[2:]-2*a[1:-1]+a[:-2])/dx**2;lb[1:-1]=(b[2:]-2*b[1:-1]+b[:-2])/dx**2
        dq=lambda p:2*p*(1-p)*(1-2*p)
        da=-ga*eps*eps*la+ga*dq(a)+R*a*b*b-A*dq(a)*q(b);db=-gb*eps*eps*lb+gb*dq(b)+R*a*a*b-A*q(a)*dq(b)
        return np.r_[da[1:-1],db[1:-1]]*dx
    best=None
    for gap in (0.,.1,.25,.5):
        a=1/(1+np.exp(np.sqrt(2)*(x+gap/2)/eps));b=1-1/(1+np.exp(np.sqrt(2)*(x-gap/2)/eps))
        r=minimize(E,np.r_[a[1:-1],b[1:-1]],jac=grad,method='L-BFGS-B',bounds=[(0,1)]*(2*(n-2)),options=dict(maxiter=20000,maxfun=40000,ftol=1e-14,gtol=1e-9))
        if best is None or r.fun<best[0]:best=(r.fun,r.x)
    y=best[1];a=np.r_[1,y[:n-2],0];b=np.r_[0,y[n-2:],1]
    W=(a*(1-a)*b*(1-b)).sum()*dx
    # separation of phi=.5 contours; crest
    ia=np.argmax(a<.5);ib=np.argmax(b>.5)
    return best[0],W,x[ib]-x[ia],np.minimum(a,b).max()
s0=lambda g:g*np.sqrt(2)*eps/6    # energy per area of one free interface
print('case            A    gamma_a gamma_b  E_pair   sigma_a+sigma_b  alpha    W_adh/s0   W(overlap)  phi.5 gap   crest')
cases={'baseline(OFF)':(4.,1.,1.),'NN ON':(4.58,1.16,1.16),'GG ON':(5.40,.75,.75),'NG ON':(3.10,1.16,.75),'NN A only':(4.58,1.,1.),'GG A only':(5.40,1.,1.),'NG A only':(3.10,1.,1.),'NN gamma only':(4.,1.16,1.16),'GG gamma only':(4.,.75,.75),'NG gamma only':(4.,1.16,.75),'c_A=.9 same':(7.6,1.,1.),'c_A=.9 opposite':(.4,1.,1.)}
out={}
for k,(A,ga,gb) in cases.items():
    e,W,gap,cr=pair(A,ga,gb);tot=s0(ga)+s0(gb);out[k]=(e,W)
    print(f'{k:15s} {A:.2f} {ga:6.2f} {gb:6.2f}   {e:.5f}  {tot:.5f}  {e/tot:.5f}  {(tot-e)/s0(1):.5f}  {W:.5e}  {gap:.3f}  {cr:.3f}')
print('c_A=.9 extremes (r=+1,+1 and +1,-1, gamma=1), the earlier mature candidate: sorting drive %.5f; W ratios %.3f %.3f'%((out['c_A=.9 opposite'][0]-out['c_A=.9 same'][0])/s0(1),out['c_A=.9 same'][1]/out['baseline(OFF)'][1],out['c_A=.9 opposite'][1]/out['baseline(OFF)'][1]))
print('W ratio to baseline: NN A only %.3f GG %.3f NG %.3f | full ON NN %.3f GG %.3f NG %.3f'%tuple(out[k][1]/out['baseline(OFF)'][1] for k in('NN A only','GG A only','NG A only','NN ON','GG ON','NG ON')))
sort=lambda N,G,X:(out[X][0]-.5*(out[N][0]+out[G][0]))/s0(1)
print('Sorting drive sigma_NG-(sigma_NN+sigma_GG)/2 in units of one free interface: full %.5f, A only %.5f, gamma only %.5f, baseline 0'%(sort('NN ON','GG ON','NG ON'),sort('NN A only','GG A only','NG A only'),sort('NN gamma only','GG gamma only','NG gamma only')))
