import numpy as np
from embryo import moving_junction as m
from embryo import interface_contact_reference as ref


def test_compiled_energy_force_and_rate_match_reference():
    rng=np.random.default_rng(11);u=rng.uniform(.2,1,(4,7,9));u/=u.sum(0);s=m.tensions()
    e,f=m.energy_force(u,s,.02,.03);ee,ff=ref.energy_force(u,s,.02,.03)
    np.testing.assert_allclose(e,ee,rtol=1e-13);np.testing.assert_allclose(f,ff,atol=2e-12)
    fixed=np.zeros((7,9),dtype=bool)
    np.testing.assert_allclose(m.velocity(u,f,fixed),ref.rate(u,f),atol=1e-12)


def test_initialization_boundary_seed_and_motion_requirement():
    u,fixed,center=m.initialize(.02,seed=.001);v,_,_=m.initialize(.02)
    np.testing.assert_allclose(u.sum(0),1,atol=5e-16)
    np.testing.assert_array_equal(u[:,fixed],v[:,fixed])
    target,_=m.sharp_target();assert np.linalg.norm(center-target)>.14
    assert 0<u[3].max()<=.001 and u.min()>=0


def test_short_evolution_energy_simplex_and_fixed_boundary():
    u,fixed,_=m.initialize(.02);end,stats=m.advance(u,m.tensions(),.02,.03,.00005,8,fixed)
    np.testing.assert_array_equal(end[:,fixed],u[:,fixed])
    assert end[3].max()==0 and stats[2]<1e-12 and stats[1]<=1e-12
    assert stats[0]<=m.energy_force(u,m.tensions(),.02,.03)[0]


def test_angle_readout_on_independent_linear_three_phase_interfaces():
    # Equilateral softmax logits: pairwise equalities are exact rays at 120 deg.
    x,y=m.coordinates(.01);center=np.array([.025,-.015]);phi=np.array([-np.pi/3,np.pi/3,np.pi])
    scores=np.array([np.cos(a)*(x-center[0])+np.sin(a)*(y-center[1]) for a in phi])/.03
    scores-=scores.max(0);w=np.exp(scores);u=np.zeros((4,*x.shape));u[:3]=w/w.sum(0)
    r=m.observe(u,.01)
    assert r['center_resolved']
    np.testing.assert_allclose(r['center'],center,atol=1e-5)
    for ring in r['rings']:
        assert ring['resolved'];np.testing.assert_allclose(ring['angles'],120.,atol=.15)


def test_angle_readout_for_manufactured_asymmetric_force_triangle():
    x,y=m.coordinates(.01);_,expected=m.sharp_target()
    theta=np.radians([0,expected[0],expected[0]+expected[1]])
    normals=np.c_[-np.sin(theta),np.cos(theta)]
    vectors=np.array([[0.,0.],normals[0],normals[0]+1.3*normals[1]])
    center=np.array([.015,-.025]);scores=np.array([v[0]*(x-center[0])+v[1]*(y-center[1]) for v in vectors])/.03
    scores-=scores.max(0);w=np.exp(scores);u=np.zeros((4,*x.shape));u[:3]=w/w.sum(0)
    r=m.observe(u,.01)
    assert r['center_resolved'];np.testing.assert_allclose(r['center'],center,atol=1e-5)
    for ring in r['rings']:
        assert ring['resolved'];np.testing.assert_allclose(ring['angles'],expected,atol=.25)
