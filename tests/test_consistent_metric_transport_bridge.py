import numpy as np
from scipy.linalg import expm
from benchmarks.consistent_metric_transport_bridge import candidate, geometry


def test_midpoint_matches_independent_constant_geometry_exponential():
    times=np.array([0.,.1,.2]);areas=np.array([.7,.7,.7]);vol=np.array([[2.,3.]]*3)
    init=np.array([2.,.3]);p=.2
    g=p*areas[0]
    generator=np.array([[-g/vol[0,0],g/vol[0,1]],[g/vol[0,0],-g/vol[0,1]]])
    amount,flux=candidate(times,areas,vol,init,p,2)
    np.testing.assert_allclose(amount[-1],expm(generator*.2)@init,atol=2e-15,rtol=0)
    np.testing.assert_allclose(np.diff(amount[:,0]),-flux,atol=2e-15,rtol=0)


def test_impermeable_variable_volumes_conserve_amount_not_concentration():
    times=np.array([0.,1.]);areas=np.array([1.,2.]);vol=np.array([[1.,2.],[2.,1.]])
    init=np.array([1.,.4]);amount,flux=candidate(times,areas,vol,init,0.,2)
    np.testing.assert_array_equal(amount,np.tile(init,(2,1)))
    np.testing.assert_array_equal(flux,[0.])
    assert not np.allclose(amount[0]/vol[0],amount[-1]/vol[-1])


def test_geometry_uses_actual_vertices_for_triangle_area_and_shell_volume():
    x=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    faces=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
    states=np.array([x,2*x]);area,vol=geometry(states,[faces,faces],np.array([[0,2,1]]))
    np.testing.assert_allclose(area,[.5,2.])
    np.testing.assert_allclose(vol,[[1/6,1/6],[8/6,8/6]])
