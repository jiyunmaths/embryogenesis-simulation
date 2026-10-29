"""Small dense pseudo-arclength continuation with explicit failure records.

The last coordinate is the scaled parameter. The caller controls state
coordinates, residual scaling, physical limits, and termination conditions.
"""
import numpy as np


def newton(fun, jac, initial, tolerance=1e-10, iterations=15):
    z=np.asarray(initial,dtype=float).copy()
    for i in range(iterations):
        f=fun(z)
        if not np.isfinite(f).all():raise RuntimeError('Nonfinite Newton residual')
        if np.max(abs(f))<tolerance:return z,i
        change=np.linalg.solve(jac(z),-f)
        length=1.
        for _ in range(18):
            candidate=z+length*change
            with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
                g=fun(candidate)
            if np.isfinite(g).all() and np.linalg.norm(g)<np.linalg.norm(f):
                z=candidate;break
            length*=.5
        else:raise RuntimeError('Newton line search failed')
    raise RuntimeError('Newton iteration budget exhausted')


def fixed_parameter(fun,jac,initial,parameter):
    def f(z):return np.r_[fun(z),z[-1]-parameter]
    def j(z):return np.vstack([jac(z),np.r_[np.zeros(len(z)-1),1.]])
    z=np.asarray(initial).copy();z[-1]=parameter
    return newton(f,j,z)[0]


def tangent(jac,z,previous=None,direction=1):
    _,singular,vh=np.linalg.svd(jac(z),full_matrices=True)
    v=vh[-1];v/=np.linalg.norm(v)
    if (v[-1]*direction if previous is None else v@previous)<0:v=-v
    return v,float(singular[-1])


def trace(fun,jac,start,limits,direction=1,step=.04,min_step=1e-5,
          max_points=1500,stop=None):
    z=np.asarray(start).copy();t,sv=tangent(jac,z,direction=direction)
    points=[z.copy()];tangents=[t.copy()];singular=[sv];steps=[0.]
    ds=step;rejects=0;reason='point_budget'
    for _ in range(max_points-1):
        prediction=z+ds*t
        def f(y):return np.r_[fun(y),(y-prediction)@t]
        def j(y):return np.vstack([jac(y),t])
        try:
            candidate,iterations=newton(f,j,prediction)
            nt,nsv=tangent(jac,candidate,previous=t)
            if np.linalg.norm(candidate-prediction)>.75*ds or nt@t<.8:
                raise RuntimeError('Continuation step changed branch direction too sharply')
        except (RuntimeError,np.linalg.LinAlgError):
            ds*=.5;rejects+=1
            if ds<min_step:reason='step_floor';break
            continue
        if candidate[-1]<limits[0] or candidate[-1]>limits[1]:
            bound=limits[0] if candidate[-1]<limits[0] else limits[1]
            fraction=(bound-z[-1])/(candidate[-1]-z[-1])
            try:
                candidate=fixed_parameter(fun,jac,z+fraction*(candidate-z),bound)
                if np.linalg.norm(candidate-z)>2*ds:raise RuntimeError('Boundary branch jump')
                nt,nsv=tangent(jac,candidate,previous=t)
            except (RuntimeError,np.linalg.LinAlgError):
                ds*=.5;rejects+=1
                if ds<min_step:reason='boundary_failure';break
                continue
            points.append(candidate);tangents.append(nt);singular.append(nsv);steps.append(ds)
            reason='parameter_boundary';break
        points.append(candidate);tangents.append(nt);singular.append(nsv);steps.append(ds)
        z=candidate;t=nt
        if stop is not None and stop(z):reason='stop_condition';break
        if iterations<=4:ds=min(step,ds*1.25)
    return dict(points=np.array(points),tangents=np.array(tangents),
                augmented_min_singular=np.array(singular),steps=np.array(steps),
                termination=reason,rejected_steps=rejects)
