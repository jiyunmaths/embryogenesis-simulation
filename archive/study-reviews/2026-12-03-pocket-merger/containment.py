"""Descriptive post-run wall-fit diagnostics. These do not alter the locked endpoint."""
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull
from prepare import IN,SH
@lru_cache(None)
def limits(S,h,theta):
    geo=dict(np.load(S/(h+'.npz'))); z=dict(np.load(IN/(h+'.npz')))
    with np.load(SH/(h+'.npz')) as f: hull=ConvexHull(f['verts']*float(geo['R'])).equations
    cut=[];exterior=[];u=np.tan(np.deg2rad(theta)/2);rs=(1+u*u)/(2*u)
    for i,x in enumerate(geo['x']):
        pts=geo['vertices'][z['b'][i]>0]-x
        _,sv,basis=np.linalg.svd(pts,full_matrices=False)
        assert sv[-1]<1e-5
        cut.append(-ConvexHull(pts@basis[:2].T).equations[:,-1].max())
        normals=hull[:,:3];mu=np.clip(abs(normals@basis[2]),0,1)
        # Support function of two opposed spherical caps, measured from face center, in units of base radius.
        support=np.where(mu>=(rs-u)/rs,rs-(rs-u)*mu,np.sqrt(1-mu**2))
        exterior.append(np.min((-hull[:,3]-normals@x)/support))
    return np.array(cut),np.array(exterior)
