import numpy as np
import pytest

from benchmarks.curved_contact_force_pilot import initialize
from benchmarks.rim_strip_retriangulation import candidate
from embryo.vertex_doublet import _closed_oriented, signed_volume_gradient


def test_retriangulation_produces_closed_shells_preserves_volumes_and_interface():
    m=initialize(2.4); x=m.initial_vertices; cells=m.cell_faces; interface=m.interface_faces
    y,newcells,_=candidate(x,cells,interface)
    assert len(y)>len(x)
    assert all(_closed_oriented(f) for f in newcells)
    assert np.array_equal(x[np.unique(interface)],y[np.unique(interface)])
    for old,new in zip(cells,newcells):
        assert signed_volume_gradient(x,old)[0] == pytest.approx(signed_volume_gradient(y,new)[0],rel=1e-12)


def test_retriangulation_is_equivariant_under_rigid_transform():
    m=initialize(2.4); x=m.initial_vertices; cells=m.cell_faces; interface=m.interface_faces
    y,faces,_=candidate(x,cells,interface)
    rot=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]]); shift=np.array([2.,-1.,.25])
    z,rotfaces,_=candidate(x@rot.T+shift,cells,interface)
    assert all(np.array_equal(a,b) for a,b in zip(faces,rotfaces))
    assert np.allclose(z,y@rot.T+shift,atol=1e-12,rtol=0)
