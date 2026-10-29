"""Alternative contact constitutive laws for explicitly registered assays.

No live transport default changes. Both laws retain the supplied contact mask
and area surrogate; the caller must declare a fixed permeability calibration.
"""
import numpy as np
from .transport import conservative_transport


def recover_geometry(delta, volumes, centers):
    v=np.asarray(volumes,dtype=float);d=np.asarray(delta,dtype=float);c=np.asarray(centers,dtype=float)
    if (v.ndim!=1 or d.shape!=(len(v),len(v)) or c.shape!=(len(v),3) or
            not all(np.isfinite(x).all() for x in [v,d,c]) or np.any(v<=0)):
        raise ValueError('Finite matching graph, volumes and centers required')
    g=v[:,None]*d;np.fill_diagonal(g,0.)
    transport=conservative_transport(g,v)
    g=transport.conductance.toarray()
    if np.linalg.norm(transport.delta.toarray()-d)>1e-12*max(1.,np.linalg.norm(d)):
        raise ValueError('Recorded operator is not conservative')
    distance=np.linalg.norm(c[:,None,:]-c[None,:,:],axis=2)
    if np.any(distance[g>0]<=1e-12):raise ValueError('Contacting centers must be distinct')
    return dict(volumes=v,centers=c,conductance=g,distance=distance,area=g*distance)


def reference_length(geometries):
    """One pooled trace match, using only caller-selected reference geometries."""
    numerator=denominator=0.
    for geom in geometries:
        v=geom['volumes']
        numerator+=np.sum(geom['area'].sum(1)/v)
        denominator+=np.sum(geom['conductance'].sum(1)/v)
    if min(numerator,denominator)<=0 or not np.isfinite([numerator,denominator]).all():
        raise ValueError('Nonzero finite reference exchange is required')
    return float(numerator/denominator)


def contact_law(geometry,law,reference):
    if not np.isfinite(reference) or reference<=0:raise ValueError('Positive reference length required')
    if law=='distance':g=geometry['conductance']
    elif law=='membrane':g=geometry['area']/reference
    else:raise ValueError('Unknown contact law: '+law)
    result=conservative_transport(g,geometry['volumes'])
    result.centers=geometry['centers'].copy()
    return result
