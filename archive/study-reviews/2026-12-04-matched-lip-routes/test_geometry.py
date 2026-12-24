"""Small checks independent of the archived large pressure solves."""
import numpy as np
from scipy.spatial import ConvexHull
from overlay import intersect, refine
from overlap import same_cells
from study import geom

def area(poly):
    v=np.unique(np.round(poly,12),axis=0)
    if len(v)<3 or np.linalg.matrix_rank(v[1:]-v[0])<2:return 0.
    return ConvexHull(v).volume

def test_overlay_area_and_orientation():
    t=np.array([[0.,0.],[1.,0.],[0.,1.]])
    u=t+[.25,0.]
    assert abs(area(intersect(t,u))-.75**2/2)<1e-12
    assert abs(area(intersect(t,u[::-1]))-area(intersect(u,t)))<1e-12
    assert abs(area(intersect(t,t))-.5)<1e-12
    assert area(intersect(t,t+1))==0

def test_single_face_split_propagates_to_both_tetrahedra():
    x=list(np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.],[0.,0.,-1.],[.5,0.,0.]]))
    t=np.array([[0,1,2,3],[0,2,1,4]])
    sub={(0,1,2):np.array([[0,5,2],[5,1,2]])}
    u,marks=refine(x,t,np.array([1,0]),sub,{(0,1):(0,5,1)})
    x=np.asarray(x)
    def info(t):
        t=t.copy();p=x[t];det=np.linalg.det(p[:,1:]-p[:,:1]);t[det<0]=t[det<0][:,[1,0,2,3]]
        return geom(dict(points=x,cells=t))
    a,b=info(t),info(u)
    assert len(u)==4 and marks.sum()==2 and a['components']==b['components']==1
    np.testing.assert_allclose([a['surface'],a['volume']],[b['surface'],b['volume']],rtol=1e-12)

def test_cell_match_is_independent_of_indices_and_local_orientation():
    x=np.eye(4,3);u=np.array([[0,1,2,3]])
    assert same_cells(x,u,x[::-1],3-u[:,::-1])==1
