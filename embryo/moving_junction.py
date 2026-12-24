"""Bounded moving-junction CPU assay for the pinned pairwise reference energy.

No volume penalty, chemistry, polarity or developmental backend integration.
Numba accelerates the exact discrete energy/force, checked against NumPy.
"""
from itertools import combinations
import numpy as np
from numba import njit
from scipy.ndimage import map_coordinates
from scipy.optimize import root, brentq
from . import interface_contact_reference as ref


def tensions():
    return np.array([[0.,1.,1.6,1.5],[1.,0.,1.3,1.5],[1.6,1.3,0.,1.5],[1.5,1.5,1.5,0.]])


def coordinates(dx):
    n=round(1./dx)
    if abs(n*dx-1)>1e-12:raise ValueError('Spacing must divide domain side 1')
    x=(np.arange(n)+.5)*dx-.5
    return np.meshgrid(x,x,indexing='ij')


def sharp_target(radius=.45):
    result=ref.sharp_junction([1.,1.3,1.6],[.2,-.15])
    return radius*np.array(result['location']),np.array(result['expected_angles'])


def sectors(x,y,center,delta,radius=.45):
    angles=2*np.pi*np.arange(3)/3
    anchors=radius*np.c_[np.cos(angles),np.sin(angles)]
    rays=anchors-center;rays/=np.linalg.norm(rays,axis=1)[:,None]
    cross=[e[0]*(y-center[1])-e[1]*(x-center[0]) for e in rays]
    # Phase 0 lies between rays 2 and 0; phase 1 between 0 and 1, etc.
    score=np.stack([np.minimum(cross[(i-1)%3],-cross[i]) for i in range(3)])/(2*delta)
    score-=score.max(axis=0);weights=np.exp(score)
    return weights/weights.sum(axis=0)


def initialize(dx,delta=.03,seed=0.,radius=.45):
    x,y=coordinates(dx);fixed=x*x+y*y>=radius*radius
    target,_=sharp_target(radius);center=target+np.array([.12,.08])
    u=np.zeros((4,*x.shape));u[:3]=sectors(x,y,center,delta,radius)
    boundary=sectors(x,y,np.zeros(2),delta,radius)
    u[:3,fixed]=boundary[:,fixed]
    if seed:
        pulse=seed*np.exp(-((x-center[0])**2+(y-center[1])**2)/(2*.09**2))
        pulse[fixed]=0.;u[:3]*=1-pulse;u[3]=pulse
    return u,fixed,center


@njit(cache=True)
def _coefficient(u,s):
    n=len(u);den=0.;num=0.;fallback=0.;count=0
    for i in range(n):
        for j in range(i+1,n):
            w=(u[i]*u[j])**2;den+=w;num+=s[i,j]*w;fallback+=s[i,j];count+=1
    if den==0:return fallback/count,np.zeros(n)
    c=num/den;d=np.zeros(n)
    for i in range(n):
        for j in range(i+1,n):
            a=2*(s[i,j]-c)/den
            d[i]+=a*u[i]*u[j]**2;d[j]+=a*u[j]*u[i]**2
    return c,d


@njit(cache=True)
def energy_force(u,s,dx,delta):
    n,nx,ny=u.shape;force=np.zeros_like(u);energy=0.
    for x in range(nx):
        for y in range(ny):
            q=u[:,x,y];c,dc=_coefficient(q,s);s2=0.;s3=0.
            for i in range(n):s2+=q[i]**2;s3+=q[i]**3
            g=1/12+s2*s2/4-s3/3;energy+=3/delta*c*g
            for i in range(n):force[i,x,y]+=3/delta*(dc[i]*g+c*q[i]*(s2-q[i]))
            for axis in range(2):
                xx=x+(axis==0);yy=y+(axis==1)
                if xx>=nx or yy>=ny:continue
                mid=.5*(q+u[:,xx,yy]);c,dc=_coefficient(mid,s);square=0.
                for i in range(n):square+=(u[i,xx,yy]-q[i])**2/dx**2
                energy+=1.5*delta*c*square
                for i in range(n):
                    common=.75*delta*dc[i]*square
                    flux=3*delta*c*(u[i,xx,yy]-q[i])/dx**2
                    force[i,x,y]+=common-flux;force[i,xx,yy]+=common+flux
    return energy*dx*dx,force


@njit(cache=True)
def velocity(u,force,fixed):
    n,nx,ny=u.shape;v=np.zeros_like(u)
    for x in range(nx):
        for y in range(ny):
            if fixed[x,y]:continue
            for i in range(n):
                for j in range(i+1,n):
                    den=(1-u[i,x,y])*(1-u[j,x,y])
                    if den<=0:continue
                    flux=u[i,x,y]*u[j,x,y]/den*(force[j,x,y]-force[i,x,y])
                    v[i,x,y]+=flux;v[j,x,y]-=flux
    return v


@njit(cache=True)
def advance(u,s,dx,delta,dt,steps,fixed):
    """Fixed-step descent; failures stop instead of silently changing the clock."""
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
                for i in range(u.shape[0]):total+=candidate[i,x,y]
                simplex=max(simplex,abs(total-1))
        max_extra=max(max_extra,float(candidate[3].max()))
        u,energy,force=candidate,en,fn
    return u,np.array([energy,max_inc,simplex,minimum,max_extra])


def observe(u,dx,delta=.03,radius=.45):
    x,y=coordinates(dx);mask=x*x+y*y<(radius-.06)**2
    product=np.prod(u[:3],axis=0);product=np.where(mask,product,-1.)
    index=np.unravel_index(np.argmax(product),product.shape)
    guess=np.array([x[index],y[index]])
    def sample(point):
        coords=((np.asarray(point)+.5)/dx-.5).reshape(2,-1)
        return np.array([map_coordinates(p,coords,order=1,mode='nearest')[0] for p in u])
    def residual(point):
        a=sample(point);return [a[0]-a[1],a[1]-a[2]]
    result=root(residual,guess)
    center=result.x;error=float(np.max(abs(np.array(residual(center)))))
    resolved=bool(np.isfinite(center).all() and error<1e-7 and np.linalg.norm(center)<radius-.18 and min(sample(center)[:3])>.1)
    rows=[]
    for distance in [4*delta,6*delta]:
        angles=np.linspace(0,2*np.pi,721);crossings=[]
        for i,j in [(0,1),(1,2),(2,0)]:
            def difference(a):
                z=sample(center+distance*np.array([np.cos(a),np.sin(a)]));return z[i]-z[j]
            values=np.array([difference(a) for a in angles]);roots=[]
            for a,b,fa,fb in zip(angles[:-1],angles[1:],values[:-1],values[1:]):
                if fa==0 or fa*fb<0:
                    t=a if fa==0 else brentq(difference,a,b,xtol=1e-13)
                    z=sample(center+distance*np.array([np.cos(t),np.sin(t)]))
                    if min(z[i],z[j])>=max(z[k] for k in range(4) if k not in [i,j]):
                        if not roots or abs(t-roots[-1])>1e-7:roots.append(float(t))
            if len(roots)==2 and abs(roots[-1]-roots[0]-2*np.pi)<1e-7:roots=roots[:1]
            crossings.append(roots)
        good=resolved and all(len(r)==1 for r in crossings)
        measured=None
        if good:
            directions=np.array([r[0] for r in crossings])
            measured=np.degrees(np.arccos(np.clip(np.cos(np.roll(directions,-1)-directions),-1,1))).tolist()
        rows.append(dict(radius=distance,resolved=bool(good),angles=measured,crossings=crossings))
    _,force=energy_force(u,tensions(),dx,delta);v=velocity(u,force,x*x+y*y>=radius*radius)
    target,expected=sharp_target(radius)
    return dict(center=center.tolist(),center_resolved=resolved,center_residual=error,distance_to_sharp=float(np.linalg.norm(center-target)),
        expected_angles=expected.tolist(),rings=rows,phase_rate=float(np.max(abs(v))),extra_phase_peak=float(u[3].max()))
