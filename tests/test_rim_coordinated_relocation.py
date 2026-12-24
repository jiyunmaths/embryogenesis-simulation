import numpy as np
import pytest

from benchmarks.curved_contact_force_pilot import initialize
from benchmarks.rim_coordinated_relocation import maximum_sample_distance, relocate
from embryo.vertex_doublet import signed_volume_gradient


def test_point_triangle_distance_uses_triangle_interior_and_edges():
    verts=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]])
    face=np.array([[0,1,2]])
    assert maximum_sample_distance(np.array([[.2,.2,2.]]),verts,face) == pytest.approx(2.)
    assert maximum_sample_distance(np.array([[2.,0.,0.]]),verts,face) == pytest.approx(1.)
    assert maximum_sample_distance(np.array([[.2,.2,0.]]),verts,face) == pytest.approx(0., abs=1e-14)


def test_relocation_keeps_interface_and_volume_and_commutes_with_rigid_motion():
    model=initialize(2.4); x=model.initial_vertices; cells=model.cell_faces; face=model.interface_faces
    y,info=relocate(x,cells,face)
    assert info['rim_neighbor_count'] > 0
    assert np.array_equal(x[np.unique(face)], y[np.unique(face)])
    for f in cells:
        assert signed_volume_gradient(y,f)[0] == pytest.approx(signed_volume_gradient(x,f)[0],rel=1e-12)
    rot=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
    offset=np.array([2.,-1.,.25])
    other,_=relocate(x@rot.T+offset,cells,face)
    assert np.allclose(other,y@rot.T+offset,rtol=0,atol=1e-12)
