"""Pilot an algebraically equivalent triangular solve in the zero-storage regime."""
import time
import numpy as np
from scipy.integrate import solve_ivp
import run as r
b,m,geo,f,s,g=r.setup();x=r.System(m,g,f,s,b['frames'][0]);ix=np.r_[np.arange(x.core),np.arange(x.ledger_start,x.size)]
def unpack(z):
    y=x.initial.copy();y[ix]=z;return y
def fun(t,z):return x.evaluate(t,unpack(z),False)[ix]
def jac(t,z):return x.jacobian(t,unpack(z))[ix][:,ix]
begin=time.monotonic()
a=solve_ivp(fun,(43.,43.5),x.initial[ix],method='BDF',rtol=1e-7,atol=x.tolerances(1)[ix],max_step=.005,jac=jac,dense_output=True)
print('core complete',a.success,a.message,a.nfev,a.njev,time.monotonic()-begin,flush=True)
np.savez_compressed(r.HERE/'block-core-pilot.npz',time=a.t,state=a.y,indices=ix)
