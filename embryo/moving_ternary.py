"""Isolated alpha=1 moving-junction reference; no developmental integration."""
import numpy as np
from numba import njit
from . import moving_junction as baseline
from . import junction_diagnostics as diagnostics
from . import junction_ternary as reference

# Geometry and the existing conservative-in-fraction mobility are unchanged.
tensions=baseline.tensions
coordinates=baseline.coordinates
initialize=baseline.initialize
sharp_target=baseline.sharp_target
velocity=baseline.velocity


@njit(cache=True)
def energy_force(u,s,dx,delta):
    energy,force=baseline.energy_force(u,s,dx,delta)
    mean=0.
    for i in range(4):
        for j in range(i+1,4):mean+=s[i,j]/6
    scale=3*mean/delta  # Registered alpha=1, not a production default.
    added=0.
    for x in range(u.shape[1]):
        for y in range(u.shape[2]):
            for i in range(4):
                for j in range(i+1,4):
                    for k in range(j+1,4):
                        a,b,c=u[i,x,y],u[j,x,y],u[k,x,y]
                        added+=scale*a*b*c
                        force[i,x,y]+=scale*b*c
                        force[j,x,y]+=scale*a*c
                        force[k,x,y]+=scale*a*b
    return energy+added*dx*dx,force


@njit(cache=True)
def advance(u,s,dx,delta,dt,steps,fixed):
    u=u.copy();energy,force=energy_force(u,s,dx,delta)
    max_inc=0.;simplex=0.;minimum=float(u.min());max_extra=float(u[3].max())
    for k in range(steps):
        v=velocity(u,force,fixed);candidate=u+dt*v
        if not np.isfinite(candidate).all() or candidate.min()<0 or candidate.max()>1:
            raise ValueError('Fixed step left simplex; no clipping or adaptive recovery')
        en,fn=energy_force(candidate,s,dx,delta)
        if en>energy+1e-12*max(1.,abs(energy)):
            raise ValueError('Fixed step increased energy')
        max_inc=max(max_inc,en-energy);minimum=min(minimum,float(candidate.min()))
        for x in range(u.shape[1]):
            for y in range(u.shape[2]):
                total=0.
                for i in range(4):total+=candidate[i,x,y]
                simplex=max(simplex,abs(total-1))
        max_extra=max(max_extra,float(candidate[3].max()))
        u,energy,force=candidate,en,fn
    return u,np.array([energy,max_inc,simplex,minimum,max_extra])


def local_readout(u,force,dx,radius=.45):
    if np.any(u[3]!=0):
        return dict(applicable=False)
    x,y=coordinates(dx);inside=x*x+y*y<radius**2
    slope=force[3]-np.sum(u[:3]*force[:3],axis=0)
    index=np.unravel_index(np.argmin(np.where(inside,slope,np.inf)),slope.shape)
    singular=inside & np.any(u[:3]>=1,axis=0)
    resolved=not np.any(singular)
    growth=None
    if resolved:
        # Do not evaluate irrelevant fixed pure vertices; no denominator clipping.
        g=np.zeros(int(inside.sum()))
        for i in range(3):
            g+=u[i,inside]/(1-u[i,inside])*(force[i,inside]-force[3,inside])
        growth=float(g.max())
    return dict(applicable=True,growth_resolved=bool(resolved),singular_voxels=int(singular.sum()),
                minimum_slope_density=float(slope[index]),negative_voxels=int(np.sum(slope[inside]<-1e-8)),
                worst_index=list(map(int,index)),worst_fractions=u[:,index[0],index[1]].tolist(),
                maximum_growth_coefficient=growth)


def observe(u,dx,delta=.03,radius=.45):
    obs=baseline.observe(u,dx,delta,radius)
    _,force=energy_force(u,tensions(),dx,delta)
    x,y=coordinates(dx);fixed=x*x+y*y>=radius**2
    obs['phase_rate']=float(np.max(abs(velocity(u,force,fixed))))
    obs['extra_phase_integral']=float(np.sum(u[3])*dx*dx)
    obs['tangents']=diagnostics.tangent_readout(u,dx,np.array(obs['center']),delta,radius)
    obs['local']=local_readout(u,force,dx,radius)
    return obs
