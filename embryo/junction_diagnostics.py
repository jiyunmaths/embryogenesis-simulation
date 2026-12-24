"""Saved-field diagnostics; no solver mutations or new time integration."""
import numpy as np
from scipy.ndimage import map_coordinates
from skimage.measure import find_contours
from . import interface_contact_reference as material
from . import moving_junction as junction


def insertion(u,q,eta):
    u=np.asarray(u,dtype=float);q=np.asarray(q,dtype=float)
    if u.shape[0]!=4 or q.shape!=u.shape[1:] or np.any(u[3]!=0):raise ValueError('Unseeded four-phase state required')
    if not np.isfinite(u).all() or not np.isfinite(q).all() or np.min(q)<0 or not np.isfinite(eta) or eta<0 or np.max(eta*q)>1:raise ValueError('Admissible positive perturbation required')
    v=u.copy();v[:3]*=1-eta*q;v[3]=eta*q
    return v


def energy_response(u,q,sigma,dx,delta=.03,amplitudes=(1e-6,1e-5,1e-4,1e-3)):
    baseline,mu=material.energy_force(u,sigma,dx,delta);measure=dx**(u.ndim-1)
    direction=np.concatenate((-u[:3]*q,q[None]),axis=0)
    slope=float(np.sum(direction*mu)*measure)
    predicted=np.zeros_like(q)
    for i in range(3):
        # Pure vertices have q=0 or no interfacial driving. Report rather than
        # divide through a rounded singularity if a probe touches a pure phase.
        if np.any((u[i]>=1)&(q>0)):raise ValueError('Probe touches a singular pure vertex')
        ratio=np.divide(u[i],1-u[i],out=np.zeros_like(q),where=u[i]<1)
        predicted+=q*ratio*(mu[i]-mu[3])
    rows=[]
    for eta in amplitudes:
        v=insertion(u,q,eta);ev,fv=material.energy_force(v,sigma,dx,delta)
        e2,_=material.energy_force(insertion(u,q,2*eta),sigma,dx,delta)
        numerical=(-3*baseline+4*ev-e2)/(2*eta)
        actual=material.rate(v,fv)[3]/eta
        discrepancy=float(np.max(abs(actual-predicted)))
        rows.append(dict(amplitude=eta,energy_change=ev-baseline,finite_difference_slope=numerical,
            derivative_error=abs(numerical-slope),scaled_rate_integral=float(np.sum(actual)*measure),
            rate_max_absolute_discrepancy=discrepancy,rate_relative_discrepancy=discrepancy/max(float(np.max(abs(predicted))),1e-12),
            simplex_error=float(np.max(abs(v.sum(0)-1)))))
    row=next(x for x in rows if x['amplitude']==1e-5)
    verified=row['derivative_error']<=1e-6+1e-4*abs(slope)
    lowering=verified and slope < -1e-8 and all(x['energy_change'] < -1e-12 for x in rows if x['amplitude'] in [1e-5,1e-4])
    return dict(baseline_energy=baseline,directional_derivative=slope,derivative_verified=bool(verified),resolved_energy_lowering=bool(lowering),
        predicted_scaled_rate_integral=float(np.sum(predicted)*measure),predicted_rate_min=float(predicted.min()),predicted_rate_max=float(predicted.max()),absent_force_max=float(np.max(abs(mu[3]))),rows=rows)


def removal_energy(u,sigma,dx,delta=.03):
    if u.shape[0]!=4 or u[3].max()>=1 or u[3].min()<0:raise ValueError('Valid four-phase fractions required')
    v=u.copy();v[:3]/=1-u[3];v[3]=0
    old,_=material.energy_force(u,sigma,dx,delta);new,_=material.energy_force(v,sigma,dx,delta)
    return dict(original_energy=old,removed_energy=new,energy_change=new-old,simplex_error=float(np.max(abs(v.sum(0)-1))))


def fit_line(points,center):
    points=np.asarray(points,dtype=float)
    base=dict(resolved=False,count=len(points))
    if len(points)<4:return base
    mean=points.mean(0);offset=points-mean
    _,_,vt=np.linalg.svd(offset,full_matrices=False);direction=vt[0]
    if direction@(mean-center)<0:direction=-direction
    normal=np.array([-direction[1],direction[0]])
    span=float(np.ptp(offset@direction));rms=float(np.sqrt(np.mean((offset@normal)**2)))
    return dict(resolved=bool(span>=.03 and rms/max(span,1e-30)<=.03),count=len(points),mean=mean.tolist(),direction=direction.tolist(),normal=normal.tolist(),span=span,rms=rms,rms_over_span=rms/max(span,1e-30))


def tangent_readout(u,dx,center,delta=.03,radius=.45):
    center=np.asarray(center);bands=[(3*delta,5*delta),(5*delta,7*delta),(7*delta,9*delta)];rows=[]
    for lo,hi in bands:
        fits=[]
        for i,j in [(0,1),(1,2),(2,0)]:
            segments=[]
            for contour in find_contours(u[i]-u[j],0):
                points=-.5+dx*(contour+.5)
                fractions=np.array([map_coordinates(p,contour.T,order=1,mode='nearest') for p in u])
                distance=np.linalg.norm(points-center,axis=1)
                others=[k for k in range(4) if k not in [i,j]]
                keep=(np.minimum(fractions[i],fractions[j])>=np.max(fractions[others],axis=0)-1e-12)&(distance>=lo)&(distance<=hi)&(np.linalg.norm(points,axis=1)<=radius-2*delta)
                indices=np.flatnonzero(keep)
                for block in np.split(indices,np.flatnonzero(np.diff(indices)>1)+1):
                    if len(block):segments.append(points[block])
            # No choosing the longest/best-fitting disconnected component.
            fit=fit_line(segments[0],center) if len(segments)==1 else dict(resolved=False,count=sum(map(len,segments)))
            fit.update(pair=[i,j],segments=len(segments));fits.append(fit)
        good=all(x['resolved'] for x in fits);row=dict(band=[lo,hi],fits=fits,resolved=good)
        if good:
            directions=np.array([f['direction'] for f in fits]);angles=np.degrees(np.arccos(np.clip(np.sum(directions*np.roll(directions,-1,axis=0),axis=1),-1,1)))
            normals=np.array([f['normal'] for f in fits]);intercepts=np.array([np.array(f['normal'])@f['mean'] for f in fits])
            origin=np.linalg.lstsq(normals,intercepts,rcond=None)[0]
            row.update(angles=angles.tolist(),intersection=origin.tolist(),center_offset=float(np.linalg.norm(origin-center)),nonconcurrence=float(np.max(abs(normals@origin-intercepts))))
        rows.append(row)
    return rows


def gaussian(dx,center,width=.09,radius=.45):
    x,y=junction.coordinates(dx);q=np.exp(-((x-center[0])**2+(y-center[1])**2)/(2*width**2));q[x*x+y*y>=radius**2]=0
    return q
