"""Experimental CPU material and sharp-contact references; no production coupling.

XMPF energy: Toth et al., arXiv:1508.04311, Eqs. 29-35. The discrete force
is the derivative of THIS face-midpoint energy, not a continuum stencil swap.
"""
from itertools import combinations
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import ConvexHull
from scipy.special import expit


def validate_tensions(sigma):
    s = np.asarray(sigma, dtype=float)
    if s.ndim != 2 or s.shape[0] != s.shape[1] or len(s) < 2:
        raise ValueError('Square tension matrix with at least two phases required')
    if not np.isfinite(s).all() or not np.array_equal(s, s.T) or np.any(np.diag(s) != 0):
        raise ValueError('Finite symmetric matrix with zero diagonal required')
    if np.any(s[np.triu_indices(len(s), 1)] <= 0):
        raise ValueError('Strictly positive pair tensions required')
    for i,j,k in combinations(range(len(s)),3):
        a=np.array([s[i,j],s[i,k],s[j,k]])
        if 2*a.max() >= a.sum():
            raise ValueError('Partial-wetting reference requires strict triangle inequalities')
    return s


def panel_tensions():
    return np.array([[0,1,1.2,1.4],[1,0,1.1,1.3],[1.2,1.1,0,1],[1.4,1.3,1,0.]])


def additive_fit(sigma):
    s=validate_tensions(sigma);pairs=list(combinations(range(len(s)),2))
    design=np.zeros((len(pairs),len(s)))
    for row,(i,j) in enumerate(pairs):design[row,[i,j]]=1
    observed=np.array([s[i,j] for i,j in pairs])
    k=np.linalg.lstsq(design,observed,rcond=None)[0]
    return k,float(np.max(abs(design@k-observed)))


def coefficient(u,sigma):
    """Weighted tension and unconstrained partial derivatives, no small-u cutoff."""
    numerator=np.zeros(u.shape[1:]);denominator=np.zeros_like(numerator)
    for i,j in combinations(range(len(u)),2):
        w=(u[i]*u[j])**2;denominator+=w;numerator+=sigma[i,j]*w
    value=np.full_like(numerator,np.mean(sigma[np.triu_indices(len(u),1)]))
    np.divide(numerator,denominator,out=value,where=denominator>0)
    derivative=np.zeros_like(u)
    for i,j in combinations(range(len(u)),2):
        factor=np.zeros_like(value)
        np.divide(2*(sigma[i,j]-value),denominator,out=factor,where=denominator>0)
        derivative[i]+=factor*u[i]*u[j]**2
        derivative[j]+=factor*u[j]*u[i]**2
    return value,derivative


def energy_force(u,sigma,dx,delta):
    """Return integral energy and derivative per voxel volume (1D or higher).

    Natural no-flux edge stencil; evolve() fixes outermost values separately.
    Callers must validate simplex and tension inputs once before integration.
    """
    c,dc=coefficient(u,sigma);sum2=np.sum(u*u,axis=0)
    g=1/12+sum2**2/4-np.sum(u**3,axis=0)/3
    force=3/delta*(dc*g+c*u*(sum2-u))
    energy=float(np.sum(3/delta*c*g))
    for axis in range(1,u.ndim):
        left=[slice(None)]*u.ndim;right=left.copy()
        left[axis]=slice(None,-1);right[axis]=slice(1,None)
        left,right=tuple(left),tuple(right)
        difference=u[right]-u[left];mid=.5*(u[left]+u[right])
        cm,dcm=coefficient(mid,sigma)
        square=np.sum(difference**2,axis=0)/dx**2
        energy+=float(np.sum(1.5*delta*cm*square))
        common=.75*delta*dcm*square
        flux=3*delta*cm*difference/dx**2
        force[left]+=common-flux;force[right]+=common+flux
    return energy*dx**(u.ndim-1),force


def rate(u,force):
    result=np.zeros_like(u)
    for i,j in combinations(range(len(u)),2):
        denom=(1-u[i])*(1-u[j]);mobility=np.zeros_like(denom)
        np.divide(u[i]*u[j],denom,out=mobility,where=denom>0)
        flux=mobility*(force[j]-force[i]);result[i]+=flux;result[j]-=flux
    return result


def planar(sigma,pair,dx,delta=.03,seed=0.):
    s=validate_tensions(sigma)
    n=round(.9/dx)
    if abs(n*dx-.9)>1e-12:raise ValueError('Domain not divisible by spacing')
    x=(np.arange(n)+.5)*dx-.45
    a=expit(x/delta);u=np.zeros((len(s),n));u[pair[0]]=a;u[pair[1]]=1-a
    if seed:
        others=[i for i in range(len(s)) if i not in pair]
        if not others:raise ValueError('No absent phase to seed')
        amount=seed*4*a*(1-a);u*=1-amount
        for i in others:u[i]=amount/len(others)
    return u


def evolve(u,sigma,dx,delta,dt,end):
    s=validate_tensions(sigma);u=np.array(u,dtype=float,copy=True)
    if min(dx,delta,dt,end)<=0 or not np.isfinite([dx,delta,dt,end]).all():raise ValueError('Positive finite clocks and spacings required')
    if u.shape[0]!=len(s) or not np.isfinite(u).all() or u.min()<0 or np.max(abs(u.sum(0)-1))>1e-12:raise ValueError('Invalid initial simplex')
    energy,force=energy_force(u,s,dx,delta);initial_energy=energy
    elapsed=0.;backtracks=0;steps=0;max_increase=0.;min_dt=dt;initial=u.copy();phase_maxima=np.max(u.reshape(len(u),-1),axis=1)
    while elapsed<end-1e-14:
        v=rate(u,force)
        for axis in range(1,u.ndim):
            for index in [0,-1]:
                edge=[slice(None)]*u.ndim;edge[axis]=index;v[tuple(edge)]=0
        trial=min(dt,end-elapsed)
        for retry in range(40):
            candidate=u+trial*v
            if candidate.min()>=0 and candidate.max()<=1 and np.isfinite(candidate).all():
                en,fn=energy_force(candidate,s,dx,delta)
                if en<=energy+1e-13*max(1.,abs(energy)):break
            trial*=.5;backtracks+=1
        else:raise RuntimeError('No admissible descent step')
        max_increase=max(max_increase,en-energy);min_dt=min(min_dt,trial)
        u,energy,force=candidate,en,fn;elapsed+=trial;steps+=1
        phase_maxima=np.maximum(phase_maxima,np.max(u.reshape(len(u),-1),axis=1))
        if steps>200000:raise RuntimeError('Bounded step budget exhausted')
    return u,dict(initial_energy=initial_energy,final_energy=energy,time=elapsed,steps=steps,
        backtracks=backtracks,minimum_dt=min_dt,max_energy_increase=max_increase,
        simplex_error=float(np.max(abs(u.sum(0)-1))),minimum_phase=float(u.min()),phase_maxima=phase_maxima.tolist(),
        boundary_change=float(np.max(abs(u[:,[0,-1]]-initial[:,[0,-1]]))))


def neumann_angles(tensions):
    s=np.asarray(tensions,dtype=float)
    if s.shape!=(3,) or not np.isfinite(s).all() or s.min()<=0 or 2*s.max()>=s.sum():raise ValueError('Strict nondegenerate tension triangle required')
    # Angles between interface rays (01,12,20), not interior triangle angles.
    return np.array([np.degrees(np.arccos(np.clip((s[k]**2-s[i]**2-s[j]**2)/(2*s[i]*s[j]),-1,1))) for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]])


def sharp_junction(tensions,start):
    s=np.asarray(tensions,dtype=float);expected=neumann_angles(s)
    angles=2*np.pi*np.arange(3)/3;anchors=np.c_[np.cos(angles),np.sin(angles)]
    def objective(x):
        d=x-anchors;length=np.linalg.norm(d,axis=1)
        if length.min()<1e-12:raise ValueError('Junction reached an anchor')
        return float(s@length),np.sum(s[:,None]*d/length[:,None],axis=0)
    result=minimize(objective,np.asarray(start,dtype=float),jac=True,method='BFGS',options=dict(gtol=1e-11,maxiter=1000))
    rays=anchors-result.x;rays/=np.linalg.norm(rays,axis=1)[:,None]
    measured=np.array([np.degrees(np.arccos(np.clip(rays[i]@rays[j],-1,1))) for i,j in [(0,1),(1,2),(2,0)]])
    return dict(location=result.x.tolist(),energy=float(result.fun),force_residual=float(np.linalg.norm(objective(result.x)[1])),
        expected_angles=expected.tolist(),angles=measured.tolist(),angle_error=float(np.max(abs(measured-expected))),optimizer_success=bool(result.success),message=str(result.message))


def polygon_area(points):
    p=np.asarray(points)
    if len(p)<3:return 0.
    return float(abs(np.sum(p[:,0]*np.roll(p[:,1],-1)-p[:,1]*np.roll(p[:,0],-1)))/2)


def _convex_intersection(a,b):
    # Ordered convex polygons, counterclockwise; Sutherland-Hodgman clipping.
    out=a.copy()
    for v,w in zip(b,np.roll(b,-1,axis=0)):
        if len(out)==0:break
        edge=w-v
        distance=lambda p:edge[0]*(p[1]-v[1])-edge[1]*(p[0]-v[0])
        new=[]
        for p,q in zip(out,np.roll(out,-1,axis=0)):
            dp,dq=distance(p),distance(q)
            if dp>=0:new.append(p)
            if (dp>=0)!=(dq>=0):new.append(p+(q-p)*dp/(dp-dq))
        out=np.asarray(new).reshape(-1,2)
    return out


def shared_face_area(a,b,normal_a,normal_b):
    """Direct contact of supplied convex planar faces; not a diffuse decoder.

    Sub-machine-scale separation is ambiguous and raises, rather than creating
    a finite-width proximity conductance. Opposed parallel, resolved gaps return 0.
    """
    a,b=np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    normals=np.asarray([normal_a,normal_b],dtype=float)
    if any(p.ndim!=2 or p.shape[1]!=3 or len(p)<3 or not np.isfinite(p).all() for p in [a,b]) or not np.isfinite(normals).all() or normals.shape!=(2,3):raise ValueError('Finite polygon faces and normals required')
    lengths=np.linalg.norm(normals,axis=1)
    if lengths.min()==0:raise ValueError('Nonzero normals required')
    n,m=normals/lengths[:,None]
    if np.linalg.norm(n+m)>1e-12:raise ValueError('Only opposed parallel faces supported')
    scale=max(float(np.max(abs(np.r_[a,b]))),float(np.ptp(np.r_[a,b],axis=0).max()),1e-100)
    tol=64*np.finfo(float).eps*scale
    if max(np.max(abs((a-a[0])@n)),np.max(abs((b-b[0])@n)))>tol:raise ValueError('Nonplanar face')
    separation=float((b.mean(0)-a.mean(0))@n)
    # Equal-plane rotated coordinates have roundoff at scale eps; an uncertainty
    # band is reported rather than inferred to be an unresolved physical gap.
    if separation>tol:return 0.
    if separation<-tol:raise ValueError('Interpenetrating opposed faces')
    if abs(separation)>4*np.finfo(float).eps*scale:raise ValueError('Unresolved face separation')
    axis=np.eye(3)[np.argmin(abs(n))];e=axis-n*(axis@n);e/=np.linalg.norm(e);f=np.cross(n,e)
    project=lambda p:np.c_[(p-a[0])@e,(p-a[0])@f]
    aa,bb=project(a),project(b)
    ha,hb=ConvexHull(aa),ConvexHull(bb)
    if len(ha.vertices)!=len(aa) or len(hb.vertices)!=len(bb):raise ValueError('Strictly convex faces without duplicate vertices required')
    aa=aa[ha.vertices];bb=bb[hb.vertices]
    return polygon_area(_convex_intersection(aa,bb))


def disk_face(radius,vertices=64,rotation=None,z=0.):
    t=2*np.pi*np.arange(vertices)/vertices
    p=np.c_[radius*np.cos(t),radius*np.sin(t),np.full(vertices,z)]
    return p if rotation is None else p@np.asarray(rotation).T
