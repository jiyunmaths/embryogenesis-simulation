import numpy as np
from embryo.fresh_finite_neighbors import target_transport
from embryo.fresh_clamped_neighbors import local_system
from embryo.attribute_persistence import rhs

def test_symmetric_incident_scaling_preserves_weighted_conservation():
    v=np.array([1.,2.,3.]);g=np.array([[0.,2.,3.],[2.,0.,4.],[3.,4.,0.]])
    d=g/v[:,None];np.fill_diagonal(d,-d.sum(axis=1))
    for scale in [0.,.001,.01,1.]:
        x=target_transport(d,0,scale)
        assert np.allclose(x.sum(axis=1),0) and np.allclose(v@x,0)
        assert np.allclose(v[:,None]*x,(v[:,None]*x).T)
        assert x[1,2]==d[1,2] and x[2,1]==d[2,1]
        assert np.isclose(x[0,1],scale*d[0,1]) and np.isclose(x[1,0],scale*d[1,0])

def test_finite_target_rhs_matches_clamp_at_identical_neighbor_state():
    state=np.array([[.3,2.,1.],[1.,3.,2.]]);v=np.array([1.,2.,3.]);g=np.array([[0.,2.,3.],[2.,0.,4.],[3.,4.,0.]])
    d=g/v[:,None];np.fill_diagonal(d,-d.sum(axis=1))
    for scale in [.001,.01,1.]:
        local,_=local_system(state,scale*d,0,2.,.02,.55)
        full=rhs(target_transport(d,0,scale),2.,.02,.55)
        assert np.allclose(local(0,state[:,0]),full(0,state.ravel()).reshape(2,3)[:,0])
