"""Frozen physical-profile refinement; no change to production or pinned kernels."""
import numpy as np
from scipy.special import expit
from . import junction_local_challenge as local
from . import junction_ternary_stable as stable
from . import junction_ternary as ternary
from . import interface_contact_reference as base


def coordinates(dx,side=.24):
    n=round(side/dx)
    if n<4 or abs(n*dx-side)>1e-12:raise ValueError('Spacing must divide physical domain')
    a=(np.arange(n)+.5)*dx-side/2
    return a,np.meshgrid(a,a,indexing='ij')


def basis(t):
    a=abs(t)
    b=np.where(a<1,2/3-a*a+.5*a**3,np.where(a<2,(2-a)**3/6,0.))
    db=np.sign(t)*np.where(a<1,-2*a+1.5*a*a,np.where(a<2,-.5*(2-a)**2,0.))
    return b,db


def profile(a,delta,source=None,origin=None,source_dx=.01):
    if source is None:
        x,y=np.meshgrid(a,a,indexing='ij');u=np.zeros((4,len(a),len(a)));grad=np.zeros((2,)+u.shape)
        u[0]=expit(x/delta);u[2]=expit(-x/delta)
        grad[0,0]=u[0]*u[2]/delta;grad[0,2]=-grad[0,0]
        return u,grad
    centers=(np.arange(source.shape[1])+.5)*source_dx-.5
    if source.shape[1]!=source.shape[2] or origin is None:raise ValueError('Square source and physical origin required')
    weights=[];derivatives=[]
    for o in origin:
        points=a+o
        # Full cardinal support must be supplied, not silently extrapolated.
        if points.min()-2*source_dx<centers[0] or points.max()+2*source_dx>centers[-1]:raise ValueError('Outside reconstruction support')
        w,dw=basis((points[:,None]-centers[None,:])/source_dx)
        if np.max(abs(w.sum(1)-1))>1e-12:raise ValueError('Partition of unity lost')
        weights.append(w);derivatives.append(dw/source_dx)
    def evaluate(wx,wy):return np.stack([wx@q@wy.T for q in source])
    return evaluate(*weights),np.stack([evaluate(derivatives[0],weights[1]),evaluate(weights[0],derivatives[1])])


def bump(x,y,radius):
    r2=(x*x+y*y)/radius**2;inside=r2<1
    psi=np.zeros_like(x);grad=np.zeros((2,)+x.shape)
    psi[inside]=np.exp(1-1/(1-r2[inside]))
    for k,z in enumerate([x,y]):grad[k,inside]=-psi[inside]*2*z[inside]/(radius**2*(1-r2[inside])**2)
    return psi,grad


def direction(u,grad,psi,gradpsi):
    v=-u*psi;v[3]=psi
    gv=-grad*psi-u[None]*gradpsi[:,None];gv[:,3]=gradpsi
    return v,gv


def continuous(u,grad,psi,gradpsi,sigma,delta,dx):
    v,gv=direction(u,grad,psi,gradpsi)
    c,dc=base.coefficient(u,sigma);g,dg=stable.potential(u)
    dc_v=np.sum(dc*v,axis=0)
    potential=3/delta*(dc_v*g+c*np.sum(dg*v,axis=0))
    gradient=1.5*delta*(dc_v*np.sum(grad*grad,axis=(0,1))+2*c*np.sum(grad*gv,axis=(0,1)))
    _,correction=ternary.correction(u,sigma,dx,delta,1.)
    terms=dict(potential=float(potential.sum()*dx*dx),gradient=float(gradient.sum()*dx*dx),
               correction=float(np.sum(correction*v)*dx*dx))
    mass=float(psi.sum()*dx*dx)
    return dict(terms=terms,integrated_slope=sum(terms.values()),mean_slope=sum(terms.values())/mass,bump_integral=mass)


def discrete(u,psi,sigma,delta,dx):
    energy,parts=local.decompose(u,sigma,dx,delta)
    total=sum(parts.values());en,force=stable.energy_force(u,sigma,dx,delta)
    v=-u*psi;v[3]=psi
    terms={k:float(np.sum(f*v)*dx*dx) for k,f in parts.items()}
    mass=float(psi.sum()*dx*dx);support=psi>0
    resolved=not np.any(u[:3,support]>=1)
    growth=None
    if resolved:
        l=np.sum(u[:3,support]/(1-u[:3,support])*(force[:3,support]-force[3,support]),axis=0)
        growth=float(np.sum(l*psi[support])*dx*dx/mass)
    return dict(terms=terms,integrated_slope=sum(terms.values()),mean_slope=sum(terms.values())/mass,
                bump_integral=mass,growth_resolved=bool(resolved),mean_growth=growth,
                energy_reconstruction_error=abs(sum(energy.values())-en),
                force_reconstruction_error=float(np.max(abs(total-force))),
                simplex_error=float(np.max(abs(u.sum(0)-1))),minimum_fraction=float(u.min()))


def agreement(a,b,absolute=1e-6,relative=.02):
    return abs(a-b)<=absolute+relative*max(abs(a),abs(b))


def sign(value,floor=1e-6):
    return 'negative' if value < -floor else 'positive' if value > floor else 'unresolved'
