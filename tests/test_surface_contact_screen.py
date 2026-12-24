"""Independent checks for the experimental three-phase mechanical screen."""
from dataclasses import replace
import numpy as np
import pytest
from scipy.optimize import minimize
from embryo.surface_contact_screen import (Settings, mesh, h, initialize, _project3,
    gradient, step, advance, arguments, energy, cap_fit, planar_check, observe)


@pytest.mark.parametrize('gain',[1.,2.,4.])
def test_tensions_change_only_at_free_surface(gain):
    c=Settings(free_gain=gain)
    base=Settings().tensions
    assert c.tensions['cell_cell']==base['cell_cell']
    assert c.tensions['cell_medium']==gain*base['cell_medium']
    assert c.tensions['alpha']==.75/gain
    assert np.all(c.coefficients>0)


def test_projection_matches_independent_constrained_optimizer():
    for x in np.random.default_rng(84).normal(size=(20,3)):
        actual=np.array(_project3(*x))
        reference=minimize(lambda y: np.sum((y-x)**2),np.ones(3)/3,
            constraints={'type':'eq','fun':lambda y: y.sum()-1},
            bounds=[(0,1)]*3,tol=1e-12)
        assert reference.success
        np.testing.assert_allclose(actual,reference.x,atol=2e-7)


@pytest.mark.parametrize('gain',[1.,4.])
def test_energy_directional_derivative_includes_cylindrical_metric_and_volume(gain):
    c=Settings(dx=.042,free_gain=gain)
    rng=np.random.default_rng(90)
    _,_,w=mesh(c)
    p=rng.uniform(.1,.8,size=(3,*w.shape))
    d=rng.normal(size=p.shape)
    g=gradient(p,c.dx,c.epsilon,c.coefficients,c.volume_stiffness,c.target)
    delta=1e-6
    numerical=(energy(p+delta*d,c)-energy(p-delta*d,c))/(2*delta)
    np.testing.assert_allclose(numerical,np.sum(g*d*w),rtol=2e-7,atol=1e-6)


@pytest.mark.parametrize('preparation',['tangent','cap'])
def test_initial_volumes_and_reflection(preparation):
    c=Settings()
    p=initialize(c,preparation); _,_,w=mesh(c)
    np.testing.assert_allclose(np.sum(h(p[:2])*w,axis=(1,2)),c.target,rtol=1e-10)
    np.testing.assert_allclose(p.sum(axis=0),1,atol=3e-16)
    np.testing.assert_allclose(p[0],p[1,:,::-1],atol=4e-15)


def test_short_trajectory_decreases_energy_and_preserves_simplex():
    c=Settings(free_gain=4)
    p=initialize(c,'cap'); before=energy(p,c)
    for _ in range(8):
        p=advance(p,8,.001875,*arguments(c))
        after=energy(p,c)
        assert after <= before+1e-12
        assert p.min()>=0
        np.testing.assert_allclose(p.sum(axis=0),1,atol=5e-16)
        before=after


def test_cap_fit_is_geometric_not_copied_from_input_tensions():
    c=Settings(dx=.007)
    p=initialize(c,'cap')
    fit=cap_fit(p,c)
    assert fit['resolved']
    assert abs(fit['angle_degrees']-2*np.degrees(np.arccos(.75)))<2
    assert cap_fit(p,replace(c,free_gain=4))==fit


def test_no_contact_and_merged_fields_cannot_pass_core_and_angle_screen():
    c=Settings(); _,_,w=mesh(c)
    p=np.zeros((3,*w.shape)); p[2]=1
    assert not cap_fit(p,c)['resolved']
    p[:2]=.5; p[2]=0
    assert observe(p,c,0)['core_components']==[0,0]


def test_planar_energy_accuracy_and_independent_contact_cost():
    for gain in (1.,4.):
        c=Settings(free_gain=gain)
        for pair in ((0,1),(0,2)):
            result=planar_check(c,.007,pair)
            assert result['relative_error']<.01
            assert result['third_phase_peak']<.01


@pytest.mark.parametrize('changes',[{'free_gain':.75},{'dx':.013},{'epsilon':float('nan')}])
def test_invalid_materials_or_mesh_rejected(changes):
    with pytest.raises(ValueError): replace(Settings(),**changes).validate()
