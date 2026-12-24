"""Reduced rigid doublet cohesive opening, not deformable cell mechanics."""
import numpy as np
from scipy.optimize import brentq

EDGES = ((0, 1), (0, 2), (1, 2))

def force(t):
    if t <= 1: return 2*t
    if t <= 3: return 4-2*t
    return -2.

def incidence():
    b=np.zeros((3,3))
    for k,(i,j) in enumerate(EDGES): b[i,k],b[j,k]=-1,1
    return b

def rhs(t,y,area,volumes,phase,branch):
    g=y[0]; eta=8*area
    out=np.zeros(9)
    if phase == 1:
        vel=force(t)-np.exp(-g/.1)
        out[0]=vel; out[1]=eta*force(t)*vel; out[2]=eta*vel*vel
    conduct=np.array([.2*area,0.,0.]) if phase == 0 else np.array([0.,.15*area,.15*area])
    if branch=='impermeable' and phase==1: conduct[:]=0
    concentrations=y[3:6]/volumes
    rates=np.array([conduct[k]*(concentrations[i]-concentrations[j]) for k,(i,j) in enumerate(EDGES)])
    out[3:6]=incidence()@rates;out[6:9]=rates
    return out

def rk4(t,y,h,area,volumes,phase,branch):
    k1=rhs(t,y,area,volumes,phase,branch)
    k2=rhs(t+h/2,y+h*k1/2,area,volumes,phase,branch)
    k3=rhs(t+h/2,y+h*k2/2,area,volumes,phase,branch)
    k4=rhs(t+h,y+h*k3,area,volumes,phase,branch)
    return y+h*(k1+2*k2+2*k3+k4)/6

def simulate(area,volumes,branch,den):
    if branch not in ('event','impermeable','uniform','fixed','subthreshold'): raise ValueError(branch)
    c=np.array([.4,.4,.4]) if branch=='uniform' else np.array([1.,.2,.3])
    y=np.r_[0.,0.,0.,c*volumes,np.zeros(3)];t=0.;phase=0
    times=[t];states=[y.copy()];phases=[phase]; events=[]
    opening=brentq(lambda z: force(z)-1.,0.,1.) if branch not in ('fixed','subthreshold') else None
    bounds=sorted(set([i/den for i in range(4*den+1)]+[1.,3.,4.]+([opening] if opening else [])))
    for end in bounds[1:]:
        # Opening is a force root, found from the load law, rather than a mapped time.
        if opening is not None and t == opening and phase==0 and not events:
            phase=1;events.append(('open',t));times.append(t);states.append(y.copy());phases.append(phase)
        h=end-t
        if h<=0: continue
        step=rk4(t,y,h,area,volumes,phase,branch)
        if phase==1 and step[0] < 0:
            dt=brentq(lambda q: rk4(t,y,q,area,volumes,phase,branch)[0],0.,h,xtol=1e-14)
            y=rk4(t,y,dt,area,volumes,phase,branch); y[0]=0.; t+=dt
            times.append(t);states.append(y.copy());phases.append(phase)
            phase=0;events.append(('close',t));times.append(t);states.append(y.copy());phases.append(phase)
            h=end-t;step=rk4(t,y,h,area,volumes,phase,branch)
        y=step;t=end;times.append(t);states.append(y.copy());phases.append(phase)
    return np.array(times),np.array(states),np.array(phases),events
