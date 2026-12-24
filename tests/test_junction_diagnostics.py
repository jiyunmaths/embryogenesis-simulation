import numpy as np
import pytest
from embryo import junction_diagnostics as d
from embryo import moving_junction as m
from embryo import interface_contact_reference as ref


def test_insertion_preserves_simplex_and_rejects_existing_phase():
    u=np.zeros((4,9));u[0]=.2;u[1]=.3;u[2]=.5;q=np.linspace(0,1,9)
    v=d.insertion(u,q,.001);np.testing.assert_allclose(v.sum(0),1,atol=1e-15)
    np.testing.assert_allclose(v[3],.001*q)
    with pytest.raises(ValueError):d.insertion(v,q,.001)
    with pytest.raises(ValueError):d.insertion(u,q,-.1)


def test_constrained_energy_derivative_and_mobility_limit():
    rng=np.random.default_rng(731);u=np.zeros((4,7,8));u[:3]=rng.uniform(.2,.8,(3,7,8));u[:3]/=u[:3].sum(0)
    q=rng.uniform(.1,.5,(7,8));r=d.energy_response(u,q,m.tensions(),.02)
    assert r['derivative_verified']
    assert r['rows'][0]['rate_relative_discrepancy']<1e-4
    assert r['rows'][0]['rate_max_absolute_discrepancy']<r['rows'][-1]['rate_max_absolute_discrepancy']


def test_energy_response_does_not_call_zero_slope_an_instability():
    u=np.zeros((4,21));u[:3]=1/3;q=np.ones(21);s=np.ones((4,4))-np.eye(4)
    r=d.energy_response(u,q,s,.01)
    assert abs(r['directional_derivative'])<1e-12
    assert not r['resolved_energy_lowering']


def test_removal_is_reverse_of_proportional_insertion():
    u=np.zeros((4,21));u[0]=.2;u[1]=.3;u[2]=.5;q=np.linspace(.1,.5,21)
    v=d.insertion(u,q,.01);r=d.removal_energy(v,m.tensions(),.01)
    expected=ref.energy_force(u,m.tensions(),.01,.03)[0]
    assert r['removed_energy']==pytest.approx(expected,abs=1e-13)
    assert r['simplex_error']<1e-12


def test_line_fit_rejects_curvature_and_does_not_force_a_center():
    t=np.linspace(-.12,.12,40);points=np.c_[t,np.full_like(t,.04)]
    fit=d.fit_line(points,np.array([0.,-.03]));assert fit['resolved']
    assert abs(np.array(fit['normal'])@fit['mean'])==pytest.approx(.04)
    theta=np.linspace(0,np.pi/2,40);curved=.1*np.c_[np.cos(theta),np.sin(theta)]
    assert not d.fit_line(curved,np.zeros(2))['resolved']


@pytest.mark.parametrize('asymmetric',[False,True])
def test_tangent_readout_straight_rays_and_independent_intersection(asymmetric):
    x,y=m.coordinates(.01);center=np.array([.015,-.025]);tensions=[1.,1.3,1.6] if asymmetric else [1.,1.,1.]
    expected=ref.neumann_angles(tensions);angles=np.radians([0,expected[0],expected[0]+expected[1]])
    normals=np.c_[-np.sin(angles),np.cos(angles)]
    vectors=np.array([[0.,0.],tensions[0]*normals[0],tensions[0]*normals[0]+tensions[1]*normals[1]])
    scores=np.array([v[0]*(x-center[0])+v[1]*(y-center[1]) for v in vectors])/.03
    scores-=scores.max(0);w=np.exp(scores);u=np.zeros((4,*x.shape));u[:3]=w/w.sum(0)
    rows=d.tangent_readout(u,.01,center+np.array([.012,-.008]))
    for r in rows:
        assert r['resolved']
        np.testing.assert_allclose(r['angles'],expected,atol=.25)
        np.testing.assert_allclose(r['intersection'],center,atol=.001)
